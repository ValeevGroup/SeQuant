#include <SeQuant/core/expressions/abstract_tensor.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/expressions/tensor_power.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/tensor_network/vertex_painter.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <cstdint>
#include <utility>

namespace sequant {

VertexPainter::VertexPainter(
    const VertexPainter::NamedIndexSet &named_indices,
    bool distinct_named_indices,
    const VertexPainter::NamedIndexColorMap *named_index_colors)
    : used_colors_(),
      named_indices_(named_indices),
      distinct_named_indices_(distinct_named_indices),
      named_index_colors_(named_index_colors) {}

std::size_t VertexPainter::to_hash_value(const AbstractTensor &tensor) const {
  // For a tensor whose bra<->ket exchange is a plain (anti)symmetry, the two
  // orientations are spellings of one array, so the tensor's "shade" (which
  // salts the colors of all of its slot and index vertices) must be invariant
  // under swapping the bra and ket ranks. Hash them as an unordered pair in
  // that case, so e.g. a half-tensor X{a;;x} and its bra/ket-swapped form
  // X{;a;x} receive the same color and canonicalize to the same form. (TNV3
  // already colors bra/ket slot and bundle vertices symmetrically for such
  // tensors; this removes the last ordered-by-bra/ket asymmetry, in the
  // core-vertex shade.) Whether the swap is admitted, and hence whether its
  // sign is recorded, remains the bundle colours' business.
  auto bra_rank = tensor._bra_rank();
  auto ket_rank = tensor._ket_rank();
  if (braket_swap_sign(tensor._braket_symmetry()).has_value() &&
      bra_rank > ket_rank) {
    std::swap(bra_rank, ket_rank);
  }
  // the states and the conjugation symmetry of a power are read off its base
  const auto *power = dynamic_cast<const TensorPower *>(&tensor);
  const Tensor *ct = as_cnumber_tensor(power ? power->base_tensor() : tensor);
  auto hashes = {hash::value(tensor._label()),
                 hash::value(bra_rank),
                 hash::value(ket_rank),
                 hash::value(tensor._aux_rank()),
                 hash::value(tensor._symmetry()),
                 hash::value(tensor._column_symmetry()),
                 hash::value(tensor._braket_symmetry())};

  auto result = to_hash_value(hashes);
  // a zero salt is not mixed in, so that undecorated tensors keep their shade
  // (bliss orders vertices by color value)
  if (const auto salt = tensor._color_salt(); salt != 0)
    hash::combine(result, salt);
  // Both states are part of a tensor's value identity (t⁺ != t and t꙳ != t
  // where they are kept). Perturb only marked tensors: bliss's canonical
  // labeling depends on colour values and hash::combine is not
  // order-preserving, so folding even a "no state" value into every colour
  // would re-spell every mark-free network.
  // Without the states in the core-vertex color, an uncolored graph for
  // C{x;m} and C꙳{y;m} is automorphic: nothing but the state distinguishes
  // the two vertices, so a canonical labeling is free to swap them, and
  // C * C꙳ would collide with C꙳ * C under one shared hash and graph.
  if (ct && (ct->adjointed() || ct->kconjugated()))
    hash::combine(result, hash::value(ct->states_code()));
  // a conjugation symmetry other than the one parity Even would give over this
  // tensor enters the shade: Even tensors add nothing in any field,
  // complex-field tensors, whose parity is unobservable, colour alike as they
  // compare alike, over a real field Odd and None both differ from Even, and a
  // tensor without bra/ket slots, which asserts no relation whatever its
  // parity, adds nothing either. The comparison is the Tensor's own
  // (even_parity_conjugation_symmetry), so only a c-number tensor is shaded
  // this way -- an operator-valued vertex takes no term.
  if (ct &&
      ct->conjugation_symmetry() != ct->even_parity_conjugation_symmetry())
    hash::combine(result, hash::value(ct->conjugation_symmetry()));
  return result;
}

VertexPainter::Color VertexPainter::operator()(const BraGroup &group) {
  Color color = slot_color(group.id + 0xff, group.variance);

  return ensure_uniqueness(color, group);
}

VertexPainter::Color VertexPainter::operator()(const KetGroup &group) {
  Color color = slot_color(group.id + 0xff00, group.variance);

  return ensure_uniqueness(color, group);
}

VertexPainter::Color VertexPainter::operator()(const AuxGroup &group) {
  Color color = slot_color(group.id + 3 * 0xff0000, group.variance);

  return ensure_uniqueness(color, group);
}

VertexPainter::Color VertexPainter::operator()(const ColumnGroup &group) {
  Color color;
  if (group.size == 1) {  // legacy coloring works for groups of size 1
    color = to_color(group.id);
  } else {
    color = to_color(
        {group.id, group.size, static_cast<std::size_t>(group.symmetry)});
  }

  return ensure_uniqueness(color, group);
}

void VertexPainter::apply_shade(std::size_t shade) { salt_ = shade; }

VertexPainter::Color VertexPainter::apply_shade(const AbstractTensor &t) {
  const auto hash = to_hash_value(t);
  Color color = to_color(hash);
  salt_ = to_hash_value(t);
  return ensure_uniqueness(color, t);
}

void VertexPainter::reset_shade() { salt_.reset(); }

VertexPainter::Color VertexPainter::operator()(const Index &idx) {
  auto it = named_indices_.find(idx);

  std::size_t pre_color;
  if (it == named_indices_.end()) {
    // anonymous index
    pre_color = idx.color();
  } else {
    if (distinct_named_indices_) {
      pre_color = static_cast<decltype(pre_color)>(
          std::distance(named_indices_.begin(), it));
    } else {  // base colors on Index::color(), but shift to keep distinct from
              // unnamed indices
      pre_color = idx.color() + 0xabcd;
      // If this named (sliced) index carries a DAG-scope loop color, fold it
      // in so that same-space named indices bound to different loops receive
      // different colors. Absent color map / absent entry => no-op, i.e.
      // byte-identical to the space-only named coloring above.
      if (auto loop_color = loop_color_of(idx))
        hash::combine(pre_color, *loop_color);
    }
  }
  // shift
  pre_color += 0xaa;

  return ensure_uniqueness(to_color(pre_color), idx);
}

VertexPainter::Color VertexPainter::operator()(const ProtoBundle &bundle) {
  Color color = to_color(Index::proto_indices_color(bundle));

  return ensure_uniqueness(color, bundle);
}

VertexPainter::Color VertexPainter::to_color(std::size_t color) const {
  return to_color({color});
}

VertexPainter::Color VertexPainter::slot_color(std::size_t color,
                                               SlotVariance variance) const {
  // an unspecified variance is not mixed in, so that the slots of tensors
  // without variances keep their colors (bliss orders vertices by color value)
  return variance == SlotVariance::Unspecified
             ? to_color(color)
             : to_color({color, static_cast<std::size_t>(variance)});
}

std::size_t VertexPainter::to_hash_value(
    std::initializer_list<std::size_t> hash_values) const {
  SEQUANT_ASSERT(hash_values.size() > 0);
  std::size_t hash = *(hash_values.begin());
  hash::combine(hash, salt());
  for (auto it = hash_values.begin() + 1; it != hash_values.end(); ++it) {
    hash::combine(hash, *it);
  }
  return hash;
}

VertexPainter::Color VertexPainter::to_color(
    std::initializer_list<std::size_t> colors) const {
  std::size_t color = to_hash_value(colors);

  if constexpr (sizeof(Color) >= sizeof(std::size_t)) {
    return color;
  } else {
    // Need to somehow fit the color into a lower precision integer. In the
    // general case, this is necessarily a lossy conversion. We make the
    // assumption that the input color is
    // - a hash, or
    // - computed from some object ID
    // In the first case, we assume that the used hash function has a uniform
    // distribution or if there is a bias, the bias is towards lower numbers.
    // This allows us to simply reuse the lower x bits of the hash as a new hash
    // (where x == CHAR_BIT * sizeof(VertexColor)). In the second case we assume
    // that such values never exceed the possible value range of VertexColor so
    // that again, we can simply take the lower x bits of color and in this case
    // even retain the numeric value representing the color. Handily, this is
    // exactly what happens when we perform a conversion into a narrower type.
    // We only have to make sure that the underlying types are unsigned as
    // otherwise the behavior is undefined.
    static_assert(std::is_unsigned_v<VertexPainter::Color>,
                  "Narrowing conversion are undefined for signed integers");
    static_assert(std::is_unsigned_v<std::size_t>,
                  "Narrowing conversion are undefined for signed integers");
    return static_cast<Color>(color);
  }
}

bool VertexPainter::may_have_same_color(const VertexData &data,
                                        const AbstractTensor &tensor) {
  return std::holds_alternative<const AbstractTensor *>(data) &&
         label(*std::get<const AbstractTensor *>(data)) == label(tensor);
}

bool VertexPainter::may_have_same_color(const VertexData &data,
                                        const BraGroup &group) {
  return std::holds_alternative<BraGroup>(data) &&
         std::get<BraGroup>(data).id == group.id &&
         std::get<BraGroup>(data).variance == group.variance;
}

bool VertexPainter::may_have_same_color(const VertexData &data,
                                        const KetGroup &group) {
  return std::holds_alternative<KetGroup>(data) &&
         std::get<KetGroup>(data).id == group.id &&
         std::get<KetGroup>(data).variance == group.variance;
}

bool VertexPainter::may_have_same_color(const VertexData &data,
                                        const AuxGroup &group) {
  return std::holds_alternative<AuxGroup>(data) &&
         std::get<AuxGroup>(data).id == group.id &&
         std::get<AuxGroup>(data).variance == group.variance;
}

bool VertexPainter::may_have_same_color(const VertexData &data,
                                        const ColumnGroup &group) {
  return std::holds_alternative<ColumnGroup>(data) &&
         std::get<ColumnGroup>(data).id == group.id;
}

bool VertexPainter::may_have_same_color(const VertexData &data,
                                        const Index &idx) {
  if (!std::holds_alternative<Index>(data)) {
    return false;
  }

  const Index &lhs = std::get<Index>(data);

  auto it1 = named_indices_.find(lhs);
  auto it2 = named_indices_.find(idx);

  if (distinct_named_indices_ && it1 != it2) {
    // Either one index is named and the other is not or both are named, but
    // are different indices
    return false;
  }

  // Two named (sliced) indices bound to different DAG-scope loops are not
  // interchangeable, even if same-space. Guards against an accidental
  // color-hash collision folding them back together in ensure_uniqueness.
  // No color map (or both entries absent) => both nullopt => no effect, i.e.
  // byte-identical to the space-only comparison below.
  if (named_index_colors_) {
    const bool lhs_named = it1 != named_indices_.end();
    const bool rhs_named = it2 != named_indices_.end();
    if (lhs_named && rhs_named && loop_color_of(lhs) != loop_color_of(idx))
      return false;
  }

  return lhs.color() == idx.color();
}

bool VertexPainter::may_have_same_color(const VertexData &data,
                                        const ProtoBundle &bundle) {
  return std::holds_alternative<const ProtoBundle *>(data) &&
         Index::proto_indices_color(*std::get<const ProtoBundle *>(data)) ==
             Index::proto_indices_color(bundle);
}

}  // namespace sequant
