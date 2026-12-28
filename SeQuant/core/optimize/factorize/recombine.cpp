#include <SeQuant/core/optimize/factorize/level.hpp>
#include <SeQuant/core/optimize/factorize/recombine.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <algorithm>
#include <map>
#include <tuple>
#include <unordered_map>
#include <utility>

namespace sequant::opt::detail::factorization {
namespace {

/// the number of assignments of the contracted and external indices to the
/// names of a table that is
/// tried at most; beyond it only one is
constexpr std::size_t max_namings = 96;

/// appends the indices of all tensors within @p expr
void collect_indices(const ExprPtr &expr, IndexSet &result) {
  if (expr->is<Tensor>()) {
    const IndexSet own = fusion::indices_of(Tensors{expr});
    result.insert(own.begin(), own.end());
  } else if (!expr->is_atom()) {
    for (const ExprPtr &sub : *expr) collect_indices(sub, result);
  }
}

IndexSet indices_in(const ExprPtr &expr) {
  IndexSet result;
  collect_indices(expr, result);
  return result;
}

/// appends the tensors of @p expr to @p tensors
/// @returns whether it is a product of tensors and numbers, however nested;
/// the numbers multiply @p scalar
bool collect_tensors(const ExprPtr &expr, Tensors &tensors, Scalar &scalar) {
  if (expr->is<Tensor>()) {
    tensors.push_back(expr);
    return true;
  }
  if (!expr->is<Product>()) return false;
  const auto &product = expr->as<Product>();
  scalar *= product.scalar();
  return std::ranges::all_of(product.factors(), [&](const ExprPtr &f) {
    return collect_tensors(f, tensors, scalar);
  });
}

/// An expression without its numerical factor
std::pair<ExprPtr, Scalar> split_scalar(const ExprPtr &expr) {
  if (!expr->is<Product>()) return {expr, Scalar(1)};
  const auto &product = expr->as<Product>();
  const Scalar scalar = product.scalar();
  if (product.factors().size() == 1) {
    auto [inner, factor] = split_scalar(product.factors().front());
    return {inner, scalar * factor};
  }
  auto result = std::make_shared<Product>();
  for (const ExprPtr &f : product.factors())
    result->append(1, f, Product::Flatten::No);
  return {result, scalar};
}

/// appends to @p terms the products of tensors that @p expr expands into, each
/// times @p factor
/// @returns false if it is not made of tensors and numbers
bool expand_into(const ExprPtr &expr, const Scalar &factor,
                 std::vector<Variant> &terms) {
  if (expr->is<Tensor>()) {
    terms.push_back({factor, Tensors{expr}});
    return true;
  }
  if (expr->is<Sum>())
    return std::ranges::all_of(
        expr->as<Sum>().summands(),
        [&](const ExprPtr &s) { return expand_into(s, factor, terms); });
  if (!expr->is<Product>()) return false;
  const auto &product = expr->as<Product>();
  std::vector<Variant> result{{factor * product.scalar(), {}}};
  for (const ExprPtr &f : product.factors()) {
    std::vector<Variant> own;
    if (!expand_into(f, Scalar(1), own)) return false;
    std::vector<Variant> next;
    for (const Variant &a : result)
      for (const Variant &b : own) {
        Variant &v = next.emplace_back(a);
        v.coefficient *= b.coefficient;
        v.tensors.insert(v.tensors.end(), b.tensors.begin(), b.tensors.end());
      }
    result = std::move(next);
  }
  terms.insert(terms.end(), result.begin(), result.end());
  return true;
}

ExprPtr product_of(const Tensors &tensors) {
  if (tensors.size() == 1) return tensors.front();
  auto product = std::make_shared<Product>();
  for (const ExprPtr &t : tensors) product->append(1, t, Product::Flatten::No);
  return product;
}

/// What identifies a value up to a numerical factor
struct Key {
  ExprPtr expr;
  Scalar factor{1};
};

/// @returns the key of @p expr, whose indices @p named are not renamed
Key key_of(const ExprPtr &expr, const Externals &named) {
  Tensors tensors;
  Scalar scalar = 1;
  // only a product of tensors has one form for every order of contraction
  if (!collect_tensors(expr, tensors, scalar)) return {expr->clone()};
  auto product = std::make_shared<Product>();
  for (const ExprPtr &t : tensors)
    product->append(1, t->clone(), Product::Flatten::No);
  ExprPtr result = product;
  canonicalize(
      result,
      CanonicalizeOptions::default_options().copy_and_set(named).copy_and_set(
          CanonicalizeOptions::IgnoreNamedIndexLabel::No));
  if (result->is<Product>()) {
    scalar *= result->as<Product>().scalar();
    if (scalar != 0)
      result->as<Product>().scale(Scalar(1) / result->as<Product>().scalar());
  }
  return {std::move(result), scalar};
}

/// Numbers distinct values
class Values {
 public:
  /// @returns the number of the value with @p key, and the factor between
  /// @p key and the key that the value was first seen with
  std::pair<std::size_t, Scalar> add(const Key &key, const ExprPtr &expr,
                                     const Scalar &scalar) {
    const std::size_t hash = key.expr->hash_value();
    for (auto [it, end] = ids_.equal_range(hash); it != end; ++it)
      if (*keys_[it->second].expr == *key.expr)
        return {it->second, key.factor / keys_[it->second].factor};
    ids_.emplace(hash, keys_.size());
    keys_.push_back(key);
    exprs_.emplace_back(expr, scalar);
    return {keys_.size() - 1, Scalar(1)};
  }
  std::optional<std::size_t> find(const Key &key) const {
    for (auto [it, end] = ids_.equal_range(key.expr->hash_value()); it != end;
         ++it)
      if (*keys_[it->second].expr == *key.expr) return it->second;
    return std::nullopt;
  }
  std::size_t size() const { return keys_.size(); }

  /// the value as first seen: @p factor times this is the value
  const std::pair<ExprPtr, Scalar> &operator[](std::size_t i) const {
    return exprs_[i];
  }

 private:
  std::vector<Key> keys_;
  std::vector<std::pair<ExprPtr, Scalar>> exprs_;
  std::unordered_multimap<std::size_t, std::size_t> ids_;
};

/// A summand of two operands
struct Summand {
  Scalar coefficient{1};
  std::array<ExprPtr, 2> operand;
};

std::optional<Summand> operands_of(const ExprPtr &summand) {
  if (!summand->is<Product>()) return std::nullopt;
  const auto &product = summand->as<Product>();
  if (product.factors().size() != 2) return std::nullopt;
  return Summand{.coefficient = product.scalar(),
                 .operand = {product.factors()[0], product.factors()[1]}};
}

/// @returns what @p a and @p b need to share to be renamed into each other:
/// all but the ordinal
std::wstring kind_of(const Index &idx) {
  std::wstring result(idx.space().base_key());
  result += L'.' + std::to_wstring(idx.space().qns().to_int32());
  if (const auto &instance = idx.basis().basis_instance())
    result += L'.' + std::to_wstring(*instance);
  return result;
}

/// indices that may be exchanged with each other
using Group = std::vector<Index>;

/// A summand with one of its operands on the left
struct Orientation {
  Scalar coefficient{1};
  ExprPtr left = {}, right = {};
  /// the external indices of the left operand only and of the right one only,
  /// by kind, see kind_of()
  std::map<std::wstring, Group> left_outer = {}, right_outer = {};
  /// the contracted indices, by kind and the slot they have on the left
  std::map<std::pair<std::wstring, int>, Group> contracted = {};
  /// what has to agree for contractions to be added up
  std::wstring pattern = {};
};

/// @returns @p s with operand @p l on the left, nothing if that operand is not
/// a product of tensors
std::optional<Orientation> orientation_of(const Summand &s, std::size_t l,
                                          const Externals &externals) {
  Tensors tensors;
  Scalar scalar = 1;
  if (!collect_tensors(s.operand[l], tensors, scalar)) return std::nullopt;
  Orientation result{.coefficient = s.coefficient,
                     .left = s.operand[l],
                     .right = s.operand[1 - l]};
  const IndexSet in_right = indices_in(result.right);
  const IndexSet in_left = fusion::indices_of(tensors);
  std::vector<Index> shared;
  for (const Index &idx : in_left) {
    if (idx.has_proto_indices()) return std::nullopt;
    if (externals.contains(idx)) {
      if (in_right.contains(idx))
        shared.push_back(idx);
      else
        result.left_outer[kind_of(idx)].push_back(idx);
    } else if (in_right.contains(idx)) {
      int kind = 0;
      for (const ExprPtr &t : tensors) {
        const auto &tensor = t->as<Tensor>();
        if (std::ranges::find(tensor.bra(), idx) != tensor.bra().end())
          kind |= fusion::Bra;
        if (std::ranges::find(tensor.ket(), idx) != tensor.ket().end())
          kind |= fusion::Ket;
        if (std::ranges::find(tensor.aux(), idx) != tensor.aux().end())
          kind |= fusion::Aux;
      }
      result.contracted[{kind_of(idx), kind}].push_back(idx);
    }
  }
  for (const Index &idx : in_right)
    if (externals.contains(idx) && !in_left.contains(idx)) {
      if (idx.has_proto_indices()) return std::nullopt;
      result.right_outer[kind_of(idx)].push_back(idx);
    }

  std::ranges::sort(shared);
  std::vector<Index> outer;
  auto &pattern = result.pattern;
  for (auto *side : {&result.left_outer, &result.right_outer}) {
    for (auto &[space, group] : *side) {
      std::ranges::sort(group);
      outer.insert(outer.end(), group.begin(), group.end());
      pattern += space + std::to_wstring(group.size());
    }
    pattern += L'|';
  }
  for (auto &[what, group] : result.contracted) {
    std::ranges::sort(group);
    pattern += what.first + std::to_wstring(what.second) + L':' +
               std::to_wstring(group.size());
  }
  std::ranges::sort(outer);
  for (const auto *group : {&outer, &shared}) {
    pattern += L'|';
    for (const Index &idx : *group) pattern += idx.full_label();
  }
  return result;
}

/// The names that the contracted and external indices of a pattern are renamed
/// to
struct Frame {
  /// in the order of the groups of the first contraction
  std::vector<Group> contracted, left_outer, right_outer;
  /// all indices that are not dummies of an operand
  Externals named;
};

/// A contraction, renamed
struct Cell {
  ExprPtr left = {};
  Key left_key = {};
  struct Column {
    ExprPtr expr;
    Key key;
    Scalar coefficient;
  };
  std::vector<Column> columns = {};
  /// the names that the external indices of the frame stand for, in the order
  /// of the groups of the frame
  std::vector<Index> placement = {};
  /// maps the frame back to this summand
  container::map<Index, Index> back = {};
};

/// The contractions of one pattern, as a table with a row per left operand and
/// placement, and a column per term of the right operand
struct Class {
  Frame frame;
  Values lefts, columns;
  /// the placements of the external indices
  std::vector<std::vector<Index>> placements;
  std::vector<container::map<Index, Index>> back;
  /// by row: placement and left value
  std::vector<std::pair<std::size_t, std::size_t>> rows;
  std::map<std::pair<std::size_t, std::size_t>, std::size_t> row_of;
  /// by row: the entries by column
  std::vector<std::map<std::size_t, Scalar>> entries;
  std::vector<std::size_t> summands;

  void add(const Cell &cell, std::size_t summand) {
    const auto [left, left_factor] =
        lefts.add(cell.left_key, cell.left, Scalar(1));
    auto p = static_cast<std::size_t>(
        std::ranges::find(placements, cell.placement) - placements.begin());
    if (p == placements.size()) {
      placements.push_back(cell.placement);
      back.push_back(cell.back);
    }
    const auto [it, added] = row_of.try_emplace({p, left}, rows.size());
    if (added) rows.push_back({p, left}), entries.emplace_back();
    for (const auto &column : cell.columns) {
      const auto [col, col_factor] =
          columns.add(column.key, column.expr, Scalar(1));
      entries[it->second].try_emplace(col, 0).first->second +=
          column.coefficient * left_factor * col_factor;
    }
    summands.push_back(summand);
  }
};

/// The tables of one sum
class Tables {
 public:
  explicit Tables(const Externals &externals) : externals_(externals) {}

  std::map<std::wstring, Class> classes;

  Class &class_of(const Orientation &o) {
    const auto [it, added] = classes.try_emplace(o.pattern);
    Frame &frame = it->second.frame;
    if (added) {
      frame.named = externals_;
      for (const auto &[_, group] : o.left_outer)
        frame.left_outer.push_back(group);
      for (const auto &[_, group] : o.right_outer)
        frame.right_outer.push_back(group);
      // under the names of the first contraction, as exporters have only so
      // many of them
      for (const auto &[_, group] : o.contracted) {
        frame.contracted.push_back(group);
        frame.named.insert(group.begin(), group.end());
      }
    }
    return it->second;
  }

  /// @returns @p o with its indices renamed to those of @p c, in the way that
  /// finds most of its terms in the table already, placed as the first of its
  /// @p images
  static std::optional<Cell> cell(const Orientation &o, const Class &c,
                                  Images images) {
    // per group of indices: what they are, and in which order they are named
    std::vector<Group> from;
    for (const auto *side : {&o.left_outer, &o.right_outer})
      for (const auto &[_, group] : *side) from.push_back(group);
    for (const auto &[_, group] : o.contracted) from.push_back(group);
    std::vector<const Group *> to;
    for (const auto *side :
         {&c.frame.left_outer, &c.frame.right_outer, &c.frame.contracted})
      for (const Group &group : *side) to.push_back(&group);
    // dummies that have a name of the frame make way for it
    IndexSet taken;
    for (const Group &group : c.frame.contracted)
      taken.insert(group.begin(), group.end());
    IndexSet own = indices_in(o.left);
    collect_indices(o.right, own);
    for (const auto &[_, group] : o.contracted)
      for (const Index &idx : group) own.erase(idx);
    // neither rename to nor away from the external ones
    IndexSet outside;
    for (const Index &idx : c.frame.named)
      if (!taken.contains(idx)) outside.insert(idx);
    for (const auto &[_, group] : o.contracted)
      outside.insert(group.begin(), group.end());
    const auto aside = fusion::fresh_names(own, taken, outside);
    std::size_t namings = 1;
    for (const Group &group : from)
      for (std::size_t n = 2; n <= group.size() && namings <= max_namings; ++n)
        namings *= n;
    const std::size_t outer = o.left_outer.size() + o.right_outer.size();

    Cell best;
    std::size_t best_found = 0;
    std::vector<std::size_t> best_hashes;
    do {
      container::map<Index, Index> map = aside;
      Cell result;
      for (std::size_t g = 0; g < from.size(); ++g)
        for (std::size_t i = 0; i < from[g].size(); ++i) {
          const Index &name = (*to[g])[i];
          if (from[g][i] != name) map.insert_or_assign(from[g][i], name);
          // contracted indices keep the names of the frame
          if (g < outer) {
            result.placement.push_back(from[g][i]);
            result.back.emplace(name, from[g][i]);
          }
        }
      result.left = transform_expr(o.left, map);
      result.left_key = key_of(result.left, c.frame.named);
      // vanishes by its symmetry
      if (result.left_key.factor == 0) return std::nullopt;
      std::vector<Variant> terms;
      const ExprPtr renamed = transform_expr(o.right, map);
      if (!expand_into(renamed, o.coefficient, terms)) return std::nullopt;
      for (const Variant &term : terms) {
        const ExprPtr expr = product_of(term.tensors);
        Key key = key_of(expr, c.frame.named);
        if (key.factor != 0)
          result.columns.push_back({expr, std::move(key), term.coefficient});
      }

      fold(result, images);

      std::size_t found = c.lefts.find(result.left_key).has_value();
      std::vector<std::size_t> hashes;
      for (const auto &column : result.columns) {
        found += 2 * c.columns.find(column.key).has_value();
        hashes.push_back(column.key.expr->hash_value());
      }
      std::ranges::sort(hashes);
      hashes.push_back(result.left_key.expr->hash_value());
      if (best_hashes.empty() || found > best_found ||
          (found == best_found && hashes < best_hashes)) {
        best = std::move(result);
        best_found = found;
        best_hashes = std::move(hashes);
      }
      // all there is to find
    } while (namings <= max_namings &&
             best_found < 2 * best.columns.size() + 1 && next_naming(from));
    return best;
  }

 private:
  /// Under a symmetrizer a contraction can be placed as any of its images;
  /// the same one is taken for all, such that they share their rows
  static void fold(Cell &cell, Images images) {
    const auto image_of = [](const Index &idx, const auto &map) {
      const auto it = map.find(idx);
      return it == map.end() ? idx : it->second;
    };
    std::vector<Index> least = cell.placement;
    const detail::Image *chosen = nullptr;
    for (const detail::Image &image : images) {
      // an image that moves an index which both operands have would have to
      // rename it within them
      if (!std::ranges::all_of(image.map, [&](const auto &moved) {
            return moved.first == moved.second ||
                   std::ranges::find(cell.placement, moved.first) !=
                       cell.placement.end();
          }))
        continue;
      std::vector<Index> placed;
      for (const Index &idx : cell.placement)
        placed.push_back(image_of(idx, image.map));
      if (std::ranges::lexicographical_compare(placed, least)) {
        least = std::move(placed);
        chosen = &image;
      }
    }
    if (!chosen) return;
    cell.placement = std::move(least);
    for (auto &[_, to] : cell.back) to = image_of(to, chosen->map);
    for (auto &column : cell.columns)
      column.coefficient *= Scalar(chosen->sign);
  }

  static bool next_naming(std::vector<Group> &from) {
    for (auto &group : from)
      if (std::ranges::next_permutation(group).found) return true;
    return false;
  }

  const Externals &externals_;
};

using Vector = std::map<std::size_t, Scalar>;

/// adds @p factor times @p what to @p to
void add_scaled(Vector &to, const Vector &what, const Scalar &factor) {
  for (const auto &[i, value] : what) {
    Scalar &entry = to.try_emplace(i, 0).first->second;
    entry += factor * value;
    if (entry == 0) to.erase(i);
  }
}

/// Linearly independent vectors, in echelon form
class Echelon {
 public:
  /// @returns the factors of the added vectors that give @p v, nothing if @p v
  /// is not a combination of them
  std::optional<Vector> express(Vector v) const {
    Vector combination;
    reduce(v, combination);
    if (!v.empty()) return std::nullopt;
    return combination;
  }

  /// @returns whether @p v is independent of the vectors added before; if so
  /// it is added
  bool add(Vector v) {
    Vector combination;
    reduce(v, combination);
    if (v.empty()) return false;
    Vector own{{rows_.size(), Scalar(1)}};
    add_scaled(own, combination, Scalar(-1));
    const std::size_t pivot = v.begin()->first;
    rows_.emplace(pivot, std::pair{std::move(v), std::move(own)});
    return true;
  }

  /// @returns what is left of @p v after removing all pivot entries, which is
  /// zero exactly if @p v is a combination of the added vectors
  Vector modulo(Vector v) const {
    // a row has entries at and after its pivot only, hence one pass
    for (const auto &[pivot, row] : rows_) {
      const auto it = v.find(pivot);
      if (it == v.end()) continue;
      const Scalar factor = it->second / row.first.begin()->second;
      add_scaled(v, row.first, -factor);
    }
    return v;
  }

  std::size_t size() const { return rows_.size(); }

  /// the reduced vectors, by their first entry
  const auto &rows() const { return rows_; }

 private:
  void reduce(Vector &v, Vector &combination) const {
    while (!v.empty()) {
      const auto it = rows_.find(v.begin()->first);
      if (it == rows_.end()) return;
      const auto &[row, own] = it->second;
      const Scalar factor = v.begin()->second / row.begin()->second;
      add_scaled(v, row, -factor);
      add_scaled(combination, own, factor);
    }
  }

  std::map<std::size_t, std::pair<Vector, Vector>> rows_;
};

/// @returns a basis of the vectors in the span of @p space whose entries are in
/// rows that @p in accepts
template <typename In>
std::vector<Vector> within(const std::vector<Vector> &space, std::size_t rows,
                           const In &in) {
  // the rows to eliminate come first
  Echelon echelon;
  for (const Vector &v : space) {
    Vector shifted;
    for (const auto &[r, value] : v)
      shifted.emplace(in(r) ? r + rows : r, value);
    echelon.add(std::move(shifted));
  }
  std::vector<Vector> result;
  for (const auto &[pivot, row] : echelon.rows()) {
    if (pivot < rows) continue;
    Vector v;
    for (const auto &[r, value] : row.first) v.emplace(r - rows, value);
    result.push_back(std::move(v));
  }
  return result;
}

/// @returns vectors whose span has the columns of the table of @p c, each a
/// product of weights of placements and factors of left operands
std::vector<Vector> directions(const Class &c,
                               const std::vector<Vector> &columns) {
  Echelon space;
  std::vector<Vector> spanning;
  for (const Vector &column : columns)
    if (space.add(column)) spanning.push_back(column);

  // what is confined to one placement or to one left operand is such a product
  std::vector<Vector> candidates;
  const std::size_t n = c.rows.size();
  for (std::size_t p = 0; p < c.placements.size(); ++p)
    for (Vector &v : within(
             spanning, n, [&](std::size_t r) { return c.rows[r].first == p; }))
      candidates.push_back(std::move(v));
  if (c.placements.size() > 1)
    for (std::size_t l = 0; l < c.lefts.size(); ++l)
      for (Vector &v : within(spanning, n, [&](std::size_t r) {
             return c.rows[r].second == l;
           }))
        candidates.push_back(std::move(v));
  std::ranges::stable_sort(candidates, {}, &Vector::size);

  Echelon chosen;
  std::vector<Vector> result;
  const auto take = [&](const Vector &v) {
    if (chosen.add(v)) result.push_back(v);
  };
  for (const Vector &v : candidates) {
    if (chosen.size() == space.size()) break;
    take(v);
  }
  // the rest placement by placement
  if (chosen.size() < space.size())
    for (const Vector &column : columns) {
      if (chosen.express(column)) continue;
      std::map<std::size_t, Vector> parts;
      for (const auto &[r, value] : column)
        parts[c.rows[r].first].emplace(r, value);
      for (const auto &[_, part] : parts) take(part);
    }
  return result;
}

/// @returns the sum of @p terms, each times its factor, as factor and value
std::pair<Scalar, ExprPtr> sum_of(
    const std::vector<std::pair<ExprPtr, Scalar>> &terms) {
  if (terms.size() == 1)
    return {terms.front().second, terms.front().first->clone()};
  std::vector<ExprPtr> summands;
  for (const auto &[expr, factor] : terms)
    summands.push_back(Level::scaled(expr->clone(), factor));
  return {Scalar(1), ex<Sum>(summands.begin(), summands.end())};
}

/// @returns the factorization of the sum of @p terms as factor and value, the
/// dummies kept apart from those of @p left
std::pair<Scalar, ExprPtr> factorized(
    const std::vector<std::pair<ExprPtr, Scalar>> &terms, const ExprPtr &left,
    const Externals &named, const Prices &prices) {
  // what the dummies must differ from: the indices of the left operand and of
  // the enclosing factors, which are among the named ones
  IndexSet forbidden = indices_in(left);
  forbidden.insert(named.begin(), named.end());
  Externals open;
  std::vector<std::pair<Tensors, Scalar>> flat_terms;
  for (const auto &[expr, factor] : terms) {
    Scalar scalar = factor;
    Tensors tensors;
    [[maybe_unused]] const bool flat = collect_tensors(expr, tensors, scalar);
    SEQUANT_ASSERT(flat);
    for (const Index &idx : fusion::indices_of(tensors))
      if (named.contains(idx)) open.insert(idx);
    flat_terms.emplace_back(std::move(tensors), scalar);
  }
  for (const Index &idx : open) forbidden.erase(idx);
  const IndexSet kept(open.begin(), open.end());
  std::vector<Term> summands;
  for (auto &[tensors, scalar] : flat_terms) {
    if (const auto fresh =
            fusion::fresh_names(fusion::indices_of(tensors), forbidden, kept);
        !fresh.empty())
      for (ExprPtr &t : tensors) t = transform_expr(t, fresh);
    summands.push_back({Variant{scalar, std::move(tensors)}});
  }
  const Level level(std::move(summands), std::move(open), std::move(forbidden),
                    prices);
  Plan plan;
  std::vector<ExprPtr> sum =
      level.solve(level.orders(nullptr), 0, 0, nullptr, plan);
  if (sum.empty()) return {Scalar(0), ex<Constant>(0)};
  if (sum.size() == 1) {
    auto [expr, factor] = split_scalar(sum.front());
    return {factor, expr};
  }
  return {Scalar(1), ex<Sum>(sum.begin(), sum.end())};
}

/// the number of cells of a table beyond which none of its terms is shared out
constexpr std::size_t max_shared_cells = 4096;

/// @returns whether the product of @p tensors is a valid tensor network with
/// the open indices @p externals: any other index is in one bra and one ket
/// slot at most, or in any two if a tensor it is on is symmetric under their
/// exchange. Rows and columns of a table that do not meet in an entry need not
/// fit each other.
bool is_network(const Tensors &tensors, const Externals &externals) {
  for (const Index &idx : fusion::indices_of(tensors)) {
    if (externals.contains(idx)) continue;
    std::size_t bra = 0, ket = 0;
    bool symmetric = false;
    for (const ExprPtr &t : tensors) {
      const auto &tensor = t->as<Tensor>();
      const auto in =
          static_cast<std::size_t>(std::ranges::count(tensor.bra(), idx));
      const auto out =
          static_cast<std::size_t>(std::ranges::count(tensor.ket(), idx));
      bra += in;
      ket += out;
      symmetric |=
          in + out > 0 && tensor.braket_symmetry() == BraKetSymmetry::Symm;
    }
    if (symmetric ? bra + ket > 2 : bra > 1 || ket > 1) return false;
  }
  return true;
}

/// @returns the tensors of @p left and of @p right, products of tensors, the
/// dummies of @p right kept apart from those of @p left, except for @p named,
/// and their numerical factor
std::pair<Tensors, Scalar> contracted(const ExprPtr &left, ExprPtr right,
                                      const IndexSet &named) {
  if (const auto fresh =
          fusion::fresh_names(indices_in(right), indices_in(left), named);
      !fresh.empty())
    right = transform_expr(right, fresh);
  std::pair<Tensors, Scalar> result{{}, Scalar(1)};
  collect_tensors(left, result.first, result.second);
  collect_tensors(right, result.first, result.second);
  return result;
}

/// by open index: how often it is in a bra and in a ket slot of tensors
/// without bra-ket symmetry
using Slots = std::map<Index, std::array<std::size_t, 2>>;

Slots slots_of(const Tensors &tensors, const Externals &externals) {
  Slots result;
  for (const ExprPtr &t : tensors) {
    const auto &tensor = t->as<Tensor>();
    if (tensor.braket_symmetry() == BraKetSymmetry::Symm) continue;
    for (const Index &idx : tensor.bra())
      if (externals.contains(idx)) ++result[idx][0];
    for (const Index &idx : tensor.ket())
      if (externals.contains(idx)) ++result[idx][1];
  }
  return result;
}

/// A combination of entries of a table that has the value zero
struct Identity {
  /// rows and columns
  std::array<std::pair<std::size_t, std::size_t>, 2> cells;
  std::array<Scalar, 2> factors;
};

/// @returns the identities among the cells of @p c that involve an entry of
/// @p columns
std::vector<Identity> identities_of(const Class &c,
                                    const std::vector<Vector> &columns,
                                    const Externals &externals, Images images) {
  if (c.rows.size() * columns.size() > max_shared_cells) return {};
  const IndexSet named(c.frame.named.begin(), c.frame.named.end());
  struct Cells {
    /// row, column, and the value of the cell in terms of the key
    std::vector<std::tuple<std::size_t, std::size_t, Scalar>> cells;
    bool used = false;
  };
  Values values;
  std::vector<Cells> found;
  for (std::size_t r = 0; r < c.rows.size(); ++r) {
    const auto [p, l] = c.rows[r];
    const ExprPtr &left = c.lefts[l].first;
    for (std::size_t col = 0; col < columns.size(); ++col) {
      const auto [tensors, scalar] =
          contracted(left, c.columns[col].first, named);
      const ExprPtr term = transform_expr(product_of(tensors), c.back[p]);
      Tensors placed;
      Scalar ignored = 1;
      collect_tensors(term, placed, ignored);
      if (!is_network(placed, externals)) continue;
      // the same value for all images, under a symmetrizer
      Key key = key_of(term, externals);
      for (const detail::Image &image : images) {
        if (image.map.empty()) continue;
        Key other = key_of(transform_expr(term, image.map), externals);
        if (other.expr->hash_value() < key.expr->hash_value()) {
          other.factor *= Scalar(image.sign);
          key = std::move(other);
        }
      }
      if (key.factor == 0) continue;
      const auto [id, factor] = values.add(key, term, Scalar(1));
      if (id == found.size()) found.emplace_back();
      found[id].cells.emplace_back(r, col, scalar * factor);
      found[id].used |= columns[col].contains(r);
    }
  }
  std::vector<Identity> result;
  for (const Cells &same : found) {
    if (!same.used) continue;
    const auto &[r0, c0, f0] = same.cells.front();
    for (std::size_t i = 1; i < same.cells.size(); ++i) {
      const auto &[r, col, f] = same.cells[i];
      result.push_back({.cells = {{{r0, c0}, {r, col}}},
                        .factors = {Scalar(1) / f0, Scalar(-1) / f}});
    }
  }
  return result;
}

/// Moves shares of the terms that fit several cells between them, such that all
/// columns are combinations of those that have no such term.
/// @returns the new columns, nothing if there are none or the rank stays
std::optional<std::vector<Vector>> shared_out(
    const Class &c, const std::vector<Vector> &columns,
    const Externals &externals, Images images) {
  Echelon all;
  for (const Vector &column : columns) all.add(column);
  if (all.size() < 2) return std::nullopt;
  const std::vector<Identity> identities =
      identities_of(c, columns, externals, images);
  if (identities.empty()) return std::nullopt;

  std::vector<char> ambiguous(columns.size(), false);
  for (const Identity &i : identities)
    for (const auto &[r, col] : i.cells) ambiguous[col] = true;
  Echelon basis;
  for (std::size_t col = 0; col < columns.size(); ++col)
    if (!ambiguous[col]) basis.add(columns[col]);
  if (basis.size() == 0 || basis.size() >= all.size()) return std::nullopt;

  // the condition that every column is a combination of the basis, which is
  // linear in the shares moved along the identities: per column and row an
  // equation in them, its constant at the end
  const std::size_t n = identities.size();
  std::map<std::pair<std::size_t, std::size_t>, Vector> equations;
  for (std::size_t col = 0; col < columns.size(); ++col)
    for (const auto &[r, value] : basis.modulo(columns[col]))
      equations[{col, r}].emplace(n, value);
  for (std::size_t j = 0; j < n; ++j) {
    std::map<std::size_t, Vector> change;
    for (const std::size_t k : {0, 1}) {
      const auto &[r, col] = identities[j].cells[k];
      add_scaled(change[col], {{r, identities[j].factors[k]}}, Scalar(1));
    }
    for (const auto &[col, v] : change)
      for (const auto &[r, value] : basis.modulo(v))
        equations[{col, r}].emplace(j, value);
  }
  Echelon system;
  for (auto &[_, equation] : equations) system.add(std::move(equation));

  // what is not determined stays where it is
  std::vector<Scalar> moved(n, Scalar(0));
  for (auto it = system.rows().rbegin(); it != system.rows().rend(); ++it) {
    const auto &[pivot, row] = *it;
    if (pivot == n) return std::nullopt;  // contradictory
    Scalar sum = 0;
    for (const auto &[j, value] : row.first)
      if (j == n)
        sum += value;
      else if (j != pivot)
        sum += value * moved[j];
    moved[pivot] = -sum / row.first.begin()->second;
  }

  std::vector<Vector> result = columns;
  for (std::size_t j = 0; j < n; ++j) {
    if (moved[j] == 0) continue;
    for (const std::size_t k : {0, 1}) {
      const auto &[r, col] = identities[j].cells[k];
      add_scaled(result[col], {{r, identities[j].factors[k]}}, moved[j]);
    }
  }
  return result;
}

/// appends the contractions that replace the summands of @p c to @p result
/// @returns false if there would not be fewer of them
bool contract(const Class &c, const Externals &externals, Images images,
              const Prices &prices, std::vector<ExprPtr> &result) {
  std::vector<Vector> columns(c.columns.size());
  for (std::size_t r = 0; r < c.entries.size(); ++r)
    for (const auto &[col, value] : c.entries[r])
      if (value != 0) columns[col].emplace(r, value);
  std::vector<Vector> found = directions(c, columns);
  if (auto other = shared_out(c, columns, externals, images)) {
    std::vector<Vector> fewer = directions(c, *other);
    if (fewer.size() < found.size()) {
      found = std::move(fewer);
      columns = std::move(*other);
    }
  }
  // a table that cancels altogether is left as it is
  if (found.empty() || found.size() >= c.summands.size()) return false;

  Echelon echelon;
  for (const Vector &v : found) echelon.add(v);
  // per direction: the terms of its right operand
  std::vector<std::vector<std::pair<ExprPtr, Scalar>>> right(found.size());
  for (std::size_t col = 0; col < columns.size(); ++col) {
    const auto factors = echelon.express(columns[col]);
    SEQUANT_ASSERT(factors);
    for (const auto &[k, factor] : *factors)
      right[k].emplace_back(c.columns[col].first, factor);
  }

  // Entries that cancel between directions still pair a left operand with a
  // term of a right operand, which need not fit each other, nor the factors
  // around the sum, which have the other side of its open indices
  const IndexSet named(c.frame.named.begin(), c.frame.named.end());
  const auto pair_of = [&](std::size_t r, const ExprPtr &term) {
    const auto [p, l] = c.rows[r];
    Tensors placed;
    Scalar ignored = 1;
    collect_tensors(
        transform_expr(
            product_of(contracted(c.lefts[l].first, term, named).first),
            c.back[p]),
        placed, ignored);
    return placed;
  };
  // the slots that the terms of the table have the open indices in
  Slots taken;
  for (std::size_t r = 0; r < c.entries.size(); ++r)
    for (const auto &[col, _] : c.entries[r])
      for (const auto &[idx, n] :
           slots_of(pair_of(r, c.columns[col].first), externals))
        for (const std::size_t side : {0, 1})
          taken[idx][side] = std::max(taken[idx][side], n[side]);
  for (std::size_t k = 0; k < found.size(); ++k)
    for (const auto &[r, _] : found[k])
      for (const auto &[term, _2] : right[k]) {
        const Tensors pair = pair_of(r, term);
        if (!is_network(pair, externals)) return false;
        for (const auto &[idx, n] : slots_of(pair, externals))
          if (n[0] > taken[idx][0] || n[1] > taken[idx][1]) return false;
      }

  for (std::size_t k = 0; k < found.size(); ++k) {
    const Vector &v = found[k];
    const auto [p0, l0] = c.rows[v.begin()->first];
    std::vector<std::pair<ExprPtr, Scalar>> left;
    for (const auto &[r, value] : v)
      if (c.rows[r].first == p0)
        left.emplace_back(c.lefts[c.rows[r].second].first, value);
    const auto [left_factor, l] = sum_of(left);
    const auto [right_factor, sum] =
        factorized(right[k], l, c.frame.named, prices);
    if (right_factor == 0) continue;
    for (const auto &[r, value] : v) {
      if (c.rows[r].second != l0) continue;
      const auto &back = c.back[c.rows[r].first];
      auto product = std::make_shared<Product>();
      product->scale(value / v.begin()->second * left_factor * right_factor);
      product->append(1, transform_expr(l, back), Product::Flatten::No);
      product->append(1, transform_expr(sum, back), Product::Flatten::No);
      result.push_back(std::move(product));
    }
  }
  return true;
}

/// @returns the summands of @p sum with the dependent contractions replaced,
/// nothing if there are none
std::optional<std::vector<ExprPtr>> recombine_sum(
    const std::vector<ExprPtr> &sum, const Externals &externals,
    const Prices &prices, Images images) {
  if (sum.size() < 2) return std::nullopt;
  Tables tables(externals);

  std::vector<std::pair<std::size_t, Summand>> open;
  for (std::size_t s = 0; s < sum.size(); ++s) {
    const auto summand = operands_of(sum[s]);
    if (!summand) continue;
    // a sum can only be the right operand
    const bool first = split_scalar(summand->operand[0]).first->is<Sum>();
    const bool second = split_scalar(summand->operand[1]).first->is<Sum>();
    if (first == second) {
      if (!first) open.emplace_back(s, *summand);
      continue;
    }
    if (const auto o = orientation_of(*summand, first ? 1 : 0, externals)) {
      Class &c = tables.class_of(*o);
      if (const auto cell = Tables::cell(*o, c, images)) c.add(*cell, s);
    }
  }
  // either operand of the others can be on the left: the one that is there
  // already, or else the one whose partner is
  for (const auto &[s, summand] : open) {
    std::optional<std::pair<Class *, Cell>> chosen;
    int chosen_score = 0;
    std::optional<Orientation> first;
    bool known = false;
    for (const std::size_t l : {0, 1}) {
      auto o = orientation_of(summand, l, externals);
      if (!o) continue;
      const auto it = tables.classes.find(o->pattern);
      if (it == tables.classes.end()) {
        if (l == 0) first = std::move(o);
        continue;
      }
      known = true;
      auto made = Tables::cell(*o, it->second, images);
      if (!made) continue;
      Cell &cell = *made;
      int score = 0;
      if (it->second.lefts.find(cell.left_key))
        score = 2;
      else if (!cell.columns.empty() &&
               it->second.columns.find(cell.columns.front().key))
        score = 1;
      if (score > chosen_score) {
        chosen.emplace(&it->second, std::move(cell));
        chosen_score = score;
      }
    }
    if (chosen) {
      chosen->first->add(chosen->second, s);
    } else if (!known && first) {  // the first summand of a pattern
      Class &c = tables.class_of(*first);
      if (const auto cell = Tables::cell(*first, c, images)) c.add(*cell, s);
    }
  }

  std::vector<char> replaced(sum.size(), false);
  std::vector<ExprPtr> added;
  for (const auto &[_, c] : tables.classes) {
    if (c.summands.size() < 2 || !contract(c, externals, images, prices, added))
      continue;
    for (const std::size_t s : c.summands) replaced[s] = true;
  }
  if (std::ranges::none_of(replaced, [](char r) { return r; }))
    return std::nullopt;
  std::vector<ExprPtr> result;
  for (std::size_t s = 0; s < sum.size(); ++s)
    if (!replaced[s]) result.push_back(sum[s]);
  result.insert(result.end(), added.begin(), added.end());
  if (result.empty()) return std::nullopt;
  return result;
}

}  // namespace

std::optional<ExprPtr> recombined(const ExprPtr &expr,
                                  const Externals &externals,
                                  const Prices &prices, Images images) {
  if (expr->is<Sum>()) {
    std::vector<ExprPtr> summands;
    bool changed = false;
    for (const ExprPtr &summand : expr->as<Sum>().summands()) {
      auto inner = recombined(summand, externals, prices, {});
      changed |= inner.has_value();
      summands.push_back(inner ? std::move(*inner) : summand);
    }
    if (auto outer = recombine_sum(summands, externals, prices, images)) {
      summands = std::move(*outer);
      changed = true;
    }
    if (!changed) return std::nullopt;
    if (summands.size() == 1) return summands.front();
    return ex<Sum>(summands.begin(), summands.end());
  }
  if (!expr->is<Product>()) return std::nullopt;
  const auto &product = expr->as<Product>();
  auto result = std::make_shared<Product>();
  result->scale(product.scalar());
  bool changed = false;
  for (std::size_t f = 0; f < product.factors().size(); ++f) {
    // open within a factor: what the others or the whole have as well
    Externals open = externals;
    // those before as they are now, with their new dummies
    for (std::size_t g = 0; g < product.factors().size(); ++g) {
      if (g == f) continue;
      const IndexSet others =
          indices_in(g < f ? result->factors()[g] : product.factors()[g]);
      open.insert(others.begin(), others.end());
    }
    auto inner = recombined(product.factors()[f], open, prices, {});
    changed |= inner.has_value();
    result->append(1, inner ? std::move(*inner) : product.factors()[f],
                   Product::Flatten::No);
  }
  if (!changed) return std::nullopt;
  return result;
}

}  // namespace sequant::opt::detail::factorization
