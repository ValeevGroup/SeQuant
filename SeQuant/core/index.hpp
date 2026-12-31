//
// Created by Eduard Valeyev on 3/20/18.
//

#ifndef SEQUANT_INDEX_H
#define SEQUANT_INDEX_H

#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/conversion.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/utility/swap.hpp>

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cwchar>
#include <functional>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/algorithm/lexicographical_compare.hpp>
#include <range/v3/range/access.hpp>
#include <range/v3/range/conversion.hpp>
#include <range/v3/view/join.hpp>
#include <range/v3/view/transform.hpp>

// change to 1 to make thread-safe
#define SEQUANT_INDEX_THREADSAFE 1

namespace sequant {

class Index;

using WstrList = std::initializer_list<std::wstring_view>;
using IndexList = std::initializer_list<Index>;

template <typename T>
concept index_or_index_label =
    (std::is_same_v<std::remove_cvref_t<T>, Index> ||
     meta::is_basic_string_convertible_v<std::remove_cvref_t<T>>);

template <typename T>
concept range_of_castables_to_index =
    (meta::is_statically_castable_v<meta::range_value_t<T>, Index>);

// clang-format off
/// @brief Index = IndexBasis + nonnegative integer ordinal

/// Index is defined by an IndexBasis and a non-negative ordinal (by default can be null).
/// Indices with ordinals greater or
/// equal to the value returned by min_tmp_label() cannot be constructed directly.
/// Unlike SeQuant1's ParticleIndex, Index supports dependencies
/// between indices to be able to express e.g. hierarchical partitioning of
/// index spaces or hierarchical nesting of spaces.
/// In a term a label names one index: indices that have one label and different protoindices
/// (`a_1<i_1>` and `a_1<i_2>`, or `a_1` and `a_1<i_1>`) do not occur together, see enforce_one_index_per_label().
///
/// Since Index objects are most of the time created from string representation,
/// Index will use default Context's index basis registry to map base labels to index spaces.
/// Since SeQuant can still operate without explicit initialization of the default
/// index basis registry Index still supports this mode. In such mode all Index objects
/// created from strings will use the same index space (see Index::default_space_attr)
/// with the base label stored into its space's base_key (ordinal, if any, is used as usual).
/// A basis instance registered under a name in that registry is printed by that name
/// (IndexBasis::base_key()) if the Index's IndexBasis carries it, as one obtained from the registry
/// does (see IndexBasis::name()); the label does not depend on the registry current when it is printed.
///
/// @note Index and other SeQuant classes currently use wide characters to
/// represent labels and other strings; this goes against some popular
/// recommendations to use narrow strings (bytestrings) everywhere. The
/// rationale for such a choice is that this makes "character"-centric operations easy without
/// the need to grok Unicode and to introduce extra dependencies such as
/// <a href="https://github.com/unicode-org/icu">ICU</a>. Many functions accept
/// bytestrings as input, but they are recoded to wide (but UTF-8 encoded)
/// strings. For optimal efficiency and simplicity users are recommended to use
/// wide strings until further notice.
// clang-format on
class Index {
 public:
  /// ordinals are represented by this type
  using ordinal_type = std::uint64_t;

  /// With default context (i.e., in absence of an index basis registry) will
  /// use this attribute to generate IndexSpace of indices from their labels
  const static IndexSpace::Attr default_space_attr;

 private:
  /// the value of ordinal_ for an Index without an ordinal
  static constexpr ordinal_type no_ordinal =
      std::numeric_limits<ordinal_type>::max();

  static ordinal_type pack_ordinal(std::optional<ordinal_type> ordinal) {
    SEQUANT_ENFORCE(!ordinal || *ordinal != no_ordinal,
                    "Index: ordinal collides with the reserved value");
    return ordinal ? *ordinal : no_ordinal;
  }

  bool has_ordinal() const noexcept { return ordinal_ != no_ordinal; }

  static auto &tmp_index_accessor() {
    // initialized so that the first call to next_tmp_index will return
    // min_tmp_index()
    static std::atomic<std::size_t> index = min_tmp_index() - 1;
    return index;
  }

  std::optional<ordinal_type> to_ordinal(meta::integral auto i) noexcept {
    if constexpr (std::is_signed_v<decltype(i)>) {
      SEQUANT_ASSERT(i >= 0);
    }
    if constexpr (std::numeric_limits<decltype(i)>::max() >
                  std::numeric_limits<ordinal_type>::max()) {
      SEQUANT_ASSERT(i <= std::numeric_limits<ordinal_type>::max());
    }
    return static_cast<ordinal_type>(i);
  }

 public:
  /// protoindices cannot be represented by small_vector because it does not
  /// accept incomplete types, see
  /// https://www.boost.org/doc/libs/master/doc/html/container/main_features.html#container.main_features.containers_of_incomplete_types
  /// N.B. hard-coding alignment should lift this restriction but it seems that
  /// alignof is still invoked (for no good reason)
  using index_vector = container::vector<Index>;

  /// @returns Ordinal of the index corresponding to the provided label. If the
  /// label is malformed, returns nullopt.
  static std::optional<std::size_t> get_ordinal(std::wstring_view label) {
    const auto underscore_position = label.rfind(L'_');
    if (underscore_position != std::wstring::npos) {
      SEQUANT_ASSERT(underscore_position + 1 <
                     label.size());  // check that there is at least one char
                                     // past the underscore
      return std::wcstol(
          label.substr(underscore_position + 1, std::wstring::npos).data(),
          NULL, 10);
    } else
      return {};
  }

  Index() = default;

  const static Index null;

  /// copy constructor
  /// @note memoized data (label, full_label) is not copied
  Index(const Index &idx) noexcept
      : basis_(idx.basis_),
        ordinal_(idx.ordinal_),
        proto_indices_(idx.proto_indices_),
        symmetric_proto_indices_(idx.symmetric_proto_indices_) {}

  /// move constructor
  /// @param[in,out] idx on output: null Index
  /// @note memoized data (label, full_label) is moved
  Index(Index &&idx) noexcept
      : basis_(idx.basis_),
        ordinal_(std::move(idx.ordinal_)),
        proto_indices_(std::move(idx.proto_indices_)),
        symmetric_proto_indices_(idx.symmetric_proto_indices_),
        labels_(std::move(idx.labels_)) {
    idx.basis_ = &null_basis();
    idx.symmetric_proto_indices_ = true;
    // moving std::optional surprisingly leaves a nonnull std::optional in its
    // wake
    idx.ordinal_ = no_ordinal;
  }

  /// copy assignment
  /// @note memoized data (label, full_label) is not copied
  Index &operator=(const Index &idx) {
    basis_ = idx.basis_;
    ordinal_ = idx.ordinal_;
    proto_indices_ = idx.proto_indices_;
    symmetric_proto_indices_ = idx.symmetric_proto_indices_;
    // memoized data that is not copied must be reset or it might be wrong
    labels_.reset();
    return *this;
  }

  /// move assignment
  /// @param[in,out] idx on output: null Index
  /// @note memoized data (label, full_label) is moved
  Index &operator=(Index &&idx) noexcept {
    basis_ = idx.basis_;
    ordinal_ = std::move(idx.ordinal_);
    proto_indices_ = std::move(idx.proto_indices_);
    symmetric_proto_indices_ = idx.symmetric_proto_indices_;
    labels_ = std::move(idx.labels_);

    idx.basis_ = &null_basis();
    idx.symmetric_proto_indices_ = true;
    // moving std::optional surprisingly leaves a nonnull std::optional in its
    // wake
    idx.ordinal_ = no_ordinal;
    return *this;
  }

  // clang-format off
  /// @name constructors from an IndexBasis
  /// The basis is taken as the registry of the default Context knows its
  /// space and instance, so it must be known there if it has a name: these
  /// throw Exception for a named basis of another registry
  /// @{
  // clang-format on

  /// @param basis the IndexBasis
  explicit Index(const IndexBasis &basis) : basis_(&normalized(basis)) {
    check_nonreserved();
  }

  /// @param basis the IndexBasis
  /// @param ord the index ordinal
  Index(const IndexBasis &basis, meta::integral auto ord)
      : basis_(&normalized(basis)), ordinal_(pack_ordinal(to_ordinal(ord))) {
    check_nonreserved();
  }

  /// @param basis the IndexBasis
  /// @param ord the index ordinal
  template <meta::integral I>
  Index(const IndexBasis &basis, std::optional<I> ord)
      : basis_(&normalized(basis)), ordinal_(pack_ordinal(ord)) {
    check_nonreserved();
  }

  /// @param basis the IndexBasis
  /// @param proto_indices labels of proto indices (all must be unique,
  /// i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  /// will and will always be sorted
  Index(const IndexBasis &basis, container::vector<Index> proto_indices,
        bool symmetric_proto_indices = true)
      : Index(basis) {
    proto_indices_ = std::move(proto_indices);
    symmetric_proto_indices_ = symmetric_proto_indices;
    canonicalize_proto_indices();
    validate_proto_indices();
  }

  /// @param basis the IndexBasis
  /// @param ord the index ordinal
  /// @param proto_indices labels of proto indices (all must be unique,
  /// i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  /// will and will always be sorted
  Index(const IndexBasis &basis, meta::integral auto ord,
        IndexList proto_indices, bool symmetric_proto_indices = true)
      : Index(basis, ord) {
    proto_indices_ = std::move(proto_indices);
    symmetric_proto_indices_ = symmetric_proto_indices;
    canonicalize_proto_indices();
    validate_proto_indices();
  }

  /// @param basis the IndexBasis
  /// @param ord the index ordinal
  /// @param proto_indices labels of proto indices (all must be unique,
  /// i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  /// will and will always be sorted
  template <meta::integral I>
  Index(const IndexBasis &basis, std::optional<I> ord, IndexList proto_indices,
        bool symmetric_proto_indices = true)
      : Index(basis, ord) {
    proto_indices_ = std::move(proto_indices);
    symmetric_proto_indices_ = symmetric_proto_indices;
    canonicalize_proto_indices();
    validate_proto_indices();
  }

  /// @param basis the IndexBasis
  /// @param proto_indices labels of proto indices (all must be unique,
  /// i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  /// will and will always be sorted
  Index(const IndexBasis &basis, IndexList proto_indices,
        bool symmetric_proto_indices = true)
      : Index(basis) {
    proto_indices_ = std::move(proto_indices);
    symmetric_proto_indices_ = symmetric_proto_indices;
    canonicalize_proto_indices();
    validate_proto_indices();
  }

  /// @param basis the IndexBasis
  /// @param ord the index ordinal
  /// @param proto_indices labels of proto indices (all must be unique,
  /// i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  /// will and will always be sorted
  Index(const IndexBasis &basis, meta::integral auto ord,
        container::vector<Index> proto_indices,
        bool symmetric_proto_indices = true)
      : Index(basis, ord) {
    proto_indices_ = std::move(proto_indices);
    symmetric_proto_indices_ = symmetric_proto_indices;
    canonicalize_proto_indices();
    validate_proto_indices();
  }

  /// @param basis the IndexBasis
  /// @param ord the index ordinal
  /// @param proto_indices labels of proto indices (all must be unique,
  /// i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  /// will and will always be sorted
  template <meta::integral I>
  Index(const IndexBasis &basis, std::optional<I> ord,
        container::vector<Index> proto_indices,
        bool symmetric_proto_indices = true)
      : Index(basis, ord) {
    proto_indices_ = std::move(proto_indices);
    symmetric_proto_indices_ = symmetric_proto_indices;
    canonicalize_proto_indices();
    validate_proto_indices();
  }

  /// @}

  /// @param label the index label, does not need to be unique, but must be
  /// convertible into an IndexSpace (@sa IndexSpace::instance ); if @p label
  /// is an rvalue reference will scavenge it for the label of the new index
  /// @warning nonexplicit to make Index creation as ergonomic as possible, at
  /// the cost of slightly increased danger
  template <basic_string_convertible String>
  Index(String &&label)
      : Index(obtain_default_index_registry()
                  ? obtain_default_index_registry()->retrieve(label)
                  : IndexBasis{IndexSpace{
                        base_label(label), IndexSpace::Type::reserved,
                        IndexSpace::QuantumNumbers::reserved}},
              to_ordinal(label), {}) {
    check_nonreserved();
    if constexpr (std::is_same_v<String, std::wstring>) {
      label_cache().label = std::move(label);
    }
  }

  /// @brief constructs an Index using an existing Index's label and space and a
  /// list of proto indices

  /// @tparam IndexOrIndexLabel either Index or a type that can be
  /// viewed/converted to a string (i.e.,
  /// `meta::is_basic_string_convertible_v<std::decay_t<IndexOrIndexLabel>>==true`)
  /// @tparam I either Index or a type that can be converted to Index
  /// @param index_or_index_label an Index or a label, does not need to be
  /// unique; if @p index_or_index_label is a label
  /// and an rvalue reference will scavenge it for the label of the new index
  /// @param proto_indices list of proto indices, or their labels (all must be
  /// unique, i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  /// will and will always be sorted
  template <index_or_index_label IndexOrIndexLabel, typename I>
  Index(IndexOrIndexLabel &&index_or_index_label,
        std::initializer_list<I> proto_indices,
        bool symmetric_proto_indices = true)
      : symmetric_proto_indices_(symmetric_proto_indices) {
    if constexpr (!std::is_same_v<std::decay_t<IndexOrIndexLabel>, Index>) {
      auto index = Index(index_or_index_label);  // give index_or_index_label by
                                                 // ref to avoid scavenging it
      basis_ = index.basis_;
      ordinal_ = index.ordinal_;
      if constexpr (!std::is_reference_v<IndexOrIndexLabel>)
        label_cache().label = std::move(index_or_index_label);
    } else {
      basis_ = index_or_index_label.basis_;
      ordinal_ = index_or_index_label.ordinal_;
    }
    if constexpr (!std::is_same_v<std::decay_t<I>, Index>) {
      if (proto_indices.size() != 0) {
        proto_indices_.reserve(proto_indices.size());
        for (const auto &plabel : proto_indices)
          proto_indices_.push_back(Index(plabel));
      }
    } else
      proto_indices_ = std::move(proto_indices);
    canonicalize_proto_indices();
    validate_proto_indices();
  }

  /// @brief constructs an Index using an existing Index's label and space and a
  /// list of proto indices

  /// @tparam IndexOrIndexLabel either Index or a type that can be
  /// viewed/converted to a string (i.e.,
  /// `meta::is_basic_string_convertible_v<std::decay_t<IndexOrIndexLabel>>==true`)
  /// @param index_or_index_label an Index or a label, does not need to be
  /// unique; if @p index_or_index_label is a label
  /// and an rvalue reference will scavenge it for the label of the new index
  /// @param proto_indices list of proto indices (all must be unique,
  /// i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  ///  will and will always be sorted
  template <index_or_index_label IndexOrIndexLabel, typename IndexContainer,
            typename = std::enable_if_t<std::is_convertible_v<
                std::remove_cvref_t<IndexContainer>, container::vector<Index>>>>
  Index(IndexOrIndexLabel &&index_or_index_label,
        IndexContainer &&proto_indices, bool symmetric_proto_indices = true)
      : proto_indices_(std::forward<IndexContainer>(proto_indices)),
        symmetric_proto_indices_(symmetric_proto_indices) {
    if constexpr (!std::is_same_v<std::decay_t<IndexOrIndexLabel>, Index>) {
      auto index = Index(index_or_index_label);  // give index_or_index_label by
                                                 // ref to avoid scavenging it
      basis_ = index.basis_;
      ordinal_ = index.ordinal_;
      if constexpr (!std::is_reference_v<IndexOrIndexLabel>)
        label_cache().label = std::move(index_or_index_label);
    } else {
      basis_ = index_or_index_label.basis_;
      ordinal_ = index_or_index_label.ordinal_;
    }
    canonicalize_proto_indices();
    validate_proto_indices();
  }

  /// @brief constructs an Index using an existing Index's label and proto
  /// indices (if any) and an IndexSpace

  /// @tparam IndexOrIndexLabel either Index or a type that can be
  /// viewed/converted to a string (i.e.,
  /// `meta::is_basic_string_convertible_v<std::decay_t<IndexOrIndexLabel>>==true`)
  /// @param[in] index_or_index_label an Index object or a label
  /// @param space (a const ref to) the IndexSpace object that specifies the
  /// space to which ths object refers to
  template <typename IndexOrIndexLabel>
  Index(IndexOrIndexLabel &&index_or_index_label, IndexSpace space) {
    if constexpr (std::is_same_v<std::decay_t<IndexOrIndexLabel>, Index>) {
      *this = std::forward<IndexOrIndexLabel>(index_or_index_label);
      rebase(std::move(space));
    } else {
      basis_ = &intern(IndexBasis(std::move(space)));
      ordinal_ = pack_ordinal(to_ordinal(index_or_index_label));
      check_nonreserved();
    }
  }

  /// return true if this is non-null

  /// @return true if `*this != null`
  explicit operator bool() const { return *this != null; }

  /// @return true if `*this != null`
  bool nonnull() const { return static_cast<bool>(*this); }

  /// @brief constructs an Index using this object's label and proto indices (if
  /// any) and a new IndexSpace
  /// @param space (a const ref to) the IndexSpace object that specifies the
  /// space to which ths object refers to
  [[nodiscard]] Index replace_space(IndexSpace space) const {
    return Index(*this, std::move(space));
  }

  /// @brief constructs an Index using this object's label and proto indices (if
  /// any), its IndexSpaceType, and a new set of QuantumNumbers
  [[nodiscard]] Index replace_qns(QuantumNumbersAttr qns) const {
    return Index(*this, IndexSpace(this->space().base_key(),
                                   this->space().attr(), std::move(qns)));
  }

  /// creates a globally-unique temporary index in basis @c basis . The label of
  /// the resulting index =
  /// basis().base_key() + '_' + temporary counter.
  /// Each call increments the current tmp counter (see next_tmp_index() ) . To
  /// make neater temporary indices unique in a given scope (e.g. a single term
  /// in an expression) use IndexFactory.
  /// @param basis the IndexBasis
  /// @return a unique temporary index in basis @c basis
  static Index make_tmp_index(const IndexBasis &basis) {
    return Index(basis, next_tmp_index(), IndexFactoryTag{});
  }

  /// creates a globally-unique temporary index in basis @c basis . The label of
  /// the resulting index =
  /// basis().base_key() + '_' + temporary counter.
  /// Each call increments the current tmp counter (see next_tmp_index() ) . To
  /// make neater temporary indices unique in a given scope (e.g. a single term
  /// in an expression) use IndexFactory.
  /// @param basis the IndexBasis
  /// @param proto_indices list of proto indices (all must be unique,
  /// i.e. duplicates are not allowed)
  /// @param symmetric_proto_indices if true, proto_indices can be permuted at
  ///  will and will always be sorted
  /// @return a unique temporary index in basis @c basis
  template <typename IndexRange, typename = std::enable_if_t<meta::is_range_v<
                                     std::remove_reference_t<IndexRange>>>>
  static Index make_tmp_index(const IndexBasis &basis,
                              IndexRange &&proto_indices,
                              bool symmetric_proto_indices = true) {
    Index result(basis, next_tmp_index(), IndexFactoryTag{});
    if constexpr (std::is_convertible_v<std::remove_reference_t<IndexRange>,
                                        Index::index_vector>) {
      result.proto_indices_ = std::forward<IndexRange>(proto_indices);
    } else {
      result.proto_indices_ = proto_indices | ranges::to<Index::index_vector>;
    }
    result.symmetric_proto_indices_ = symmetric_proto_indices;
    result.canonicalize_proto_indices();
    result.validate_proto_indices();
    return result;
  }

  template <std::ranges::contiguous_range View>
    requires(std::same_as<std::remove_cvref_t<std::ranges::range_value_t<View>>,
                          char> ||
             std::same_as<std::remove_cvref_t<std::ranges::range_value_t<View>>,
                          wchar_t>)
  static auto base_label_end(View &&label) {
    using std::ranges::begin;
    using std::ranges::end;
    using CharT = std::remove_cvref_t<std::ranges::range_value_t<View>>;

    auto it = std::ranges::find(label, static_cast<CharT>('_'));
    if (it != end(label)) {
      return it;
    }

    it = std::ranges::find_if(label, [](CharT c) {
      if constexpr (std::same_as<CharT, char>) {
        return c >= 0 && std::isdigit(static_cast<unsigned char>(c));
      }
      return std::iswdigit(c) != 0;
    });

    if (it != end(label) && it != begin(label)) {
      return it;
    }

    return end(label);
  }

  /// @param label an Index label (e.g., returned by Index::label())
  /// @return base part of @p label
  template <std::ranges::contiguous_range View>
    requires(std::same_as<std::remove_cvref_t<std::ranges::range_value_t<View>>,
                          char> ||
             std::same_as<std::remove_cvref_t<std::ranges::range_value_t<View>>,
                          wchar_t>)
  static std::wstring base_label(View &&label) {
    using std::ranges::begin;
    auto end = base_label_end(label);

    if constexpr (std::same_as<
                      std::remove_cvref_t<std::ranges::range_value_t<View>>,
                      char>) {
      return toUtf16(std::string_view(
          &(*begin(label)), std::ranges::distance(begin(label), end)));
    } else {
      return std::wstring(begin(label), end);
    }
  }

  template <typename CharT>
  static std::wstring base_label(const CharT *label) {
    return base_label(std::basic_string_view<CharT>{label});
  }

  template <typename Char, typename = std::enable_if_t<meta::is_char_v<Char>>>
  static std::wstring base_label(Char label) {
    return toUtf16(label);
  }

  /// @return the memoized label as a UTF-8 encoded wide-character string
  /// @note label format is `base` or `base_ordinal`, `base` being
  /// basis().base_key()
  /// @warning this does not include the proto index labels, use
  /// Index::full_label() instead
  std::wstring_view label() const {
    auto &label = label_cache().label;
    if (!label) {
      label = basis_->base_key();
      if (has_ordinal()) {
        *label += L'_';
        *label += std::to_wstring(ordinal_);
      }
    }
    return *label;
  }

  /// @return the ordinal
  std::optional<ordinal_type> ordinal() const noexcept {
    return has_ordinal() ? std::optional<ordinal_type>(ordinal_) : std::nullopt;
  }

  /// @return A string label representable in ASCII encoding
  /// @warning not to be used with proto indices
  /// @brief Replaces non-ascii wstring characters with human-readable analogs,
  ///        each such UTF-8 character will be encoded by one or more chars.
  /// @note Maps: `↑` -> `a`, `↓` -> `b`, and all greek characters to their
  ///       english language equivalents (e.g. `α` -> `alpha`, `Ξ` -> `XI`,
  ///       etc.)
  [[deprecated(
      "use to_string to produce TiledArray-compatible index label "
      "representation")]] std::string
  ascii_label() const;

  /// @return A UTF-8 encoded narrow-character string label
  /// @warning not to be used with proto indices
  std::string to_string() const;

  /// @return the full label as a UTF-8 encoded wide-character string
  /// @warning this includes the proto index labels (if any), use
  /// Index::label() instead if only want the label
  std::wstring_view full_label() const {
    if (!has_proto_indices() && !basis_->unnamed_instance()) return label();
    if (labels_ && labels_->full_label) return *labels_->full_label;
    std::wstring result(label());
    result += L"<";
    using namespace std::literals;
    result +=
        ranges::views::transform(proto_indices_,
                                 [](const Index &idx) -> std::wstring_view {
                                   return idx.full_label();
                                 }) |
        ranges::views::join(L", "sv) | ranges::to<std::wstring>();
    if (basis_->unnamed_instance()) result += basis_->instance_suffix();
    result += L">";
    auto &full_label = label_cache().full_label;
    full_label = std::move(result);
    return *full_label;
  }

  /// @brief makes a new label by appending a suffix to the label

  /// Appends @p suffix to the label itself (if plain) or to its core (if
  /// composite)
  /// @param suffix a string to append to the label
  /// @return `this->label()` with @p suffix appended
  template <typename WS, typename = std::enable_if_t<(
                             meta::is_wstring_convertible_v<std::decay_t<WS>>)>>
  [[nodiscard]] std::wstring make_label_plus_suffix(WS &&suffix) const {
    return Index::make_label_plus_suffix(this->label(),
                                         std::forward<WS>(suffix));
  }

  /// @brief makes a new label by appending a suffix to the label

  /// Appends @p suffix to @p label itself (if plain) or to its core (if
  /// composite)
  /// @param label the label to append the suffix to
  /// @param suffix a string to append to the label
  /// @return `this->label()` with @p suffix appended
  template <typename WS1, typename WS2,
            typename = std::enable_if_t<
                (meta::is_wstring_or_view_v<std::decay_t<WS1>> &&
                 meta::is_wstring_convertible_v<std::decay_t<WS2>>)>>
  [[nodiscard]] static std::wstring make_label_plus_suffix(WS1 &&label,
                                                           WS2 &&suffix) {
    auto underscore_position = label.find(L'_');
    std::wstring result;
    if (underscore_position == std::wstring::npos) {
      result = std::forward<WS1>(label);
      result += suffix;
    } else {
      result = label.substr(0, underscore_position);
      result += suffix;
      result += label.substr(underscore_position);
    }
    return result;
  }

  /// @brief makes a new label by removing a substring from the label

  /// Removes @p substr from the label itself (if plain) or from its core (if
  /// composite)
  /// @param substr a string to remove from the label
  /// @return `this->label()` with @p substr removed
  template <typename WS, typename = std::enable_if_t<(
                             meta::is_wstring_convertible_v<std::decay_t<WS>>)>>
  [[nodiscard]] std::wstring make_label_minus_substring(WS &&substr) const {
    return Index::make_label_minus_substring(this->label(),
                                             std::forward<WS>(substr));
  }

  /// @brief makes a new label by removing a substring from the label

  /// Removes @p substr from @p label itself (if plain) or from its core (if
  /// composite)
  /// @param label the label to remove the substring from
  /// @param substr a string to remove from the label
  /// @return `this->label()` with @p substr removed
  template <typename WS1, typename WS2,
            typename = std::enable_if_t<
                (meta::is_wstring_or_view_v<std::decay_t<WS1>> &&
                 meta::is_wstring_convertible_v<std::decay_t<WS2>>)>>
  [[nodiscard]] static std::wstring make_label_minus_substring(WS1 &&label,
                                                               WS2 &&substr) {
    auto underscore_position = label.find(L'_');
    std::wstring result;

    auto erase = [](auto &result, const auto &substr) {
      auto pos = result.find(substr);
      if (pos != std::wstring::npos) {
        if constexpr (std::is_same_v<std::decay_t<WS2>, std::wstring> ||
                      std::is_same_v<std::decay_t<WS2>, std::wstring_view>) {
          result.erase(pos, substr.size());
        } else if constexpr (std::is_same_v<std::decay_t<WS2>,
                                            const wchar_t[]> ||
                             std::is_same_v<std::decay_t<WS2>, wchar_t[]> ||
                             std::is_same_v<std::decay_t<WS2>,
                                            const wchar_t *> ||
                             std::is_same_v<std::decay_t<WS2>, wchar_t *>) {
          result.erase(pos, std::strlen(substr));
        } else {
          result.erase(pos, 1);
        }
      }
    };

    if (underscore_position == std::wstring::npos) {
      result = std::forward<WS1>(label);
      erase(result, substr);
    } else {
      result = label.substr(0, underscore_position);
      erase(result, substr);
      result += label.substr(underscore_position);
    }
    return result;
  }

  /// @return the IndexSpace object
  const IndexSpace &space() const noexcept { return basis_->space(); }

  /// @return the IndexBasis object (the space plus the basis instance, if any)
  const IndexBasis &basis() const noexcept { return *basis_; }

  /// @return a copy of this Index (same label, proto indices and their
  /// symmetry) with basis instance @p basis_instance as the default registry
  /// knows it, so a registered instance carries its name and extent (see
  /// IndexBasisRegistry::resolve())
  [[nodiscard]] Index replace_basis_instance(
      IndexBasis::optional_instance basis_instance) const;

  /// @return true if this index has proto indices
  bool has_proto_indices() const noexcept { return !proto_indices_.empty(); }
  /// @return the list of proto indices of this index
  const index_vector &proto_indices() const noexcept { return proto_indices_; }
  /// @return true if the index is symmetric with respect to the permutation of
  /// protoindices
  bool symmetric_proto_indices() const noexcept {
    return symmetric_proto_indices_;
  }
  /// drops the proto indices from this Index
  /// @return a copy of this Index without proto indices
  Index drop_proto_indices() const noexcept {
    // the factory-tag constructor skips the reserved-ordinal check, which a
    // temporary index would trip
    return Index(basis_, ordinal(), IndexFactoryTag{});
  }

  std::wstring to_latex() const noexcept;

  /// @param protoindex_range a range of Index objects
  /// @return the color of the protoindices
  /// @sa Index::color()
  template <typename Range>
  static auto proto_indices_color(const Range &protoindex_range) noexcept {
    auto space_attr_view =
        protoindex_range | ranges::views::transform([](const Index &idx) {
          return static_cast<int64_t>(idx.space().attr());
        });
    auto result = hash::range(ranges::begin(space_attr_view),
                              ranges::end(space_attr_view));
    for (const Index &idx : protoindex_range)
      if (idx.basis().has_basis_instance()) {
        hash::combine(result, int64_t(*idx.basis().basis_instance()));
      }
    return result;
  }

  /// @return the color of the protoindices
  /// @sa Index::color()
  auto proto_indices_color() const {
    return proto_indices_color(proto_indices_);
  }

  /// Color of an Index = hash of its basis and of the bases of its
  /// protoindices
  /// @return the color of this object
  auto color() const {
    auto result = has_proto_indices() ? proto_indices_color()
                                      : hash::value(int64_t(space().attr()));
    if (has_proto_indices()) hash::combine(result, int64_t(space().attr()));
    if (basis_->has_basis_instance()) {
      hash::combine(result, int64_t(*basis_->basis_instance()));
    }
    return result;
  }

  /// @brief re-homes this index into @p basis: same ordinal (a generated /
  /// tmp ordinal is kept as-is, unlike the public ordinal ctor), same
  /// proto-index bundle unless @p proto_indices is given, same bundle
  /// symmetry
  /// @return the re-homed index
  Index with_basis(
      const IndexBasis &basis,
      std::optional<index_vector> proto_indices = std::nullopt) const {
    Index result = has_ordinal() ? Index(basis, ordinal_, IndexFactoryTag{})
                                 : Index(basis);
    result.proto_indices_ =
        proto_indices ? std::move(*proto_indices) : proto_indices_;
    result.symmetric_proto_indices_ = symmetric_proto_indices_;
    result.canonicalize_proto_indices();
    result.validate_proto_indices();
    return result;
  }

  /// @brief re-homes this index into @p space (its own basis, i.e. without a
  /// basis instance), see with_basis()
  /// @return the re-homed index
  Index with_space(
      const IndexSpace &space,
      std::optional<index_vector> proto_indices = std::nullopt) const {
    return with_basis(IndexBasis{space}, std::move(proto_indices));
  }

  /// @return the smallest index of a generated index
  static std::size_t min_tmp_index() noexcept;

  /// @return a unique temporary index, its value is equal to or greater than
  /// that returned by min_tmp_index()
  static std::size_t next_tmp_index() noexcept {
    return ++tmp_index_accessor();
  }

  /// resets the temporary index counter so that the next call to
  /// next_tmp_index() will return the value returned by min_tmp_index()
  /// @warning should only to be used when reproducibility matters (e.g. unit
  /// testing)
  static void reset_tmp_index() noexcept;

  /// @brief index replacement
  /// replaces this object with its image in the Index map, as a simultaneous
  /// substitution: an image is not replaced further. If this object was not
  /// found in the map, its protoindices are replaced, and then this object is
  /// replaced if the result is in the map.
  /// @param index_map maps Index to Index
  /// @return false if no replacements were made
  /// @sa replace_proto_indices_of_images
  template <template <typename, typename, typename... Args> class Map,
            typename... Args>
  bool transform(const Map<Index, Index, Args...> &index_map) noexcept {
    auto replace_this = [&]() {
      auto it = index_map.find(*this);
      if (it == index_map.end()) return false;
      *this = it->second;
      return true;
    };

    bool mutated = replace_this();
    if (!mutated && transform_proto_indices(index_map)) {
      // protoindices mutated, try replacing this again
      mutated = true;
      replace_this();
    }
    if (mutated) labels_.reset();
    return mutated;
  }

  /// replaces each protoindex by its image in @p index_map (if any)
  /// @param index_map maps Index to Index
  /// @return true if any protoindex was replaced
  template <template <typename, typename, typename... Args> class Map,
            typename... Args>
  bool transform_proto_indices(
      const Map<Index, Index, Args...> &index_map) noexcept {
    bool mutated = false;
    for (auto &&subidx : proto_indices_) {
      SEQUANT_ASSERT(!subidx.has_proto_indices());
      if (subidx.transform(index_map)) mutated = true;
    }
    if (mutated) {
      canonicalize_proto_indices();
      labels_.reset();
    }
    return mutated;
  }

  /// compares Index objects by space and ordinal (the label up to the basis
  /// name); protoindices and the basis instance, named or not, are ignored
  /// @sa Index::label()
  struct LabelCompare {
    bool operator()(const Index &first, const Index &second) const {
      if (first.space() != second.space())
        return first.space() < second.space();
      else
        return first.ordinal() < second.ordinal();
    }
  };

  /// compares Index objects using full labels only
  /// @note since full label is defined by the space, ordinal,
  /// protoindices and basis only, comparison uses them directly for
  /// efficiency
  /// @sa Index::full_label()
  struct FullLabelCompare {
    bool operator()(const Index &first, const Index &second) const {
      if (first.space() != second.space())
        return first.space() < second.space();
      else if (first.ordinal() != second.ordinal())
        return first.ordinal() < second.ordinal();
      else if (first.proto_indices() != second.proto_indices())
        return ranges::lexicographical_compare(
            first.proto_indices(), second.proto_indices(), FullLabelCompare{});
      else
        return first.basis() < second.basis();
    }
  };

  /// compares Index objects using type only (but since type is defined by the
  /// *values* of proto indices those are not ignored); the basis last
  struct TypeCompare {
    bool operator()(const Index &first, const Index &second) const {
      if (first.space() != second.space())
        return first.space() < second.space();
      else if (first.proto_indices() != second.proto_indices())
        return ranges::lexicographical_compare(
            first.proto_indices(), second.proto_indices(), FullLabelCompare{});
      else
        return first.basis() < second.basis();
    }
  };

  /// tests equality of Index objects using type only (but since type is defined
  /// by the *values* of proto indices those are not ignored), basis included
  struct TypeEquality {
    bool operator()(const Index &first, const Index &second) const {
      bool result = (first.basis() == second.basis()) &&
                    (first.proto_indices() == second.proto_indices());
      return result;
    }
  };

 private:
  /// points to an interned basis (see intern()), hence never null
  const IndexBasis *basis_ = &null_basis();
  /// stored unpacked, with no_ordinal for none, to leave room for the bool
  /// below in what would be the padding of a std::optional
  ordinal_type ordinal_ = no_ordinal;
  // an unordered set of unique indices on which this index depends on
  // whether proto_indices_ is symmetric w.r.t. permutations; if true,
  // proto_indices_ will be ordered
  index_vector proto_indices_{};
  bool symmetric_proto_indices_ = true;

  /// memoized labels; allocated on first use
  struct LabelCache {
    std::optional<std::wstring> label;
    std::optional<std::wstring> full_label;
  };
  mutable std::unique_ptr<LabelCache> labels_;

  LabelCache &label_cache() const {
    if (!labels_) labels_ = std::make_unique<LabelCache>();
    return *labels_;
  }

  /// sorts proto_indices_ if symmetric_proto_indices_
  inline void canonicalize_proto_indices() noexcept;

  /// validate protoindices
  /// @warning no-op unless SEQUANT_ASSERT_ENABLED is defined
  /// @pre use SEQUANT_ASSERT to assert that there are no duplicate or null
  /// indices among protoindices
  inline void validate_proto_indices() const;

  /// throws std::invalid_argument if the ordinal is among reserved for
  /// generated Index objects
  inline void check_nonreserved() const {
    if (has_ordinal() && ordinal_ >= min_tmp_index()) {
      throw Exception(
          "Index ctor: ordinal must be less than the value returned by "
          "min_tmp_index()");
    }
  }

  template <typename Char, typename = std::enable_if_t<meta::is_char_v<Char>>>
  static inline std::optional<ordinal_type> to_ordinal(Char) noexcept {
    return std::nullopt;
  }

  template <std::ranges::contiguous_range View>
    requires(std::same_as<std::remove_cvref_t<std::ranges::range_value_t<View>>,
                          char> ||
             std::same_as<std::remove_cvref_t<std::ranges::range_value_t<View>>,
                          wchar_t>)
  static std::optional<ordinal_type> to_ordinal(View &&label) noexcept {
    auto end = base_label_end(label);

    if (end == std::ranges::end(label)) {
      return std::nullopt;
    }

    if (*end == '_') {
      ++end;
    }

    SEQUANT_ASSERT(end != std::ranges::end(label));

    std::basic_string_view<
        std::remove_cvref_t<std::ranges::range_value_t<View>>>
        view(&(*end), std::ranges::distance(end, std::ranges::end(label)));
    return string_to<ordinal_type>(view);
  }

  template <typename CharT>
  static std::optional<ordinal_type> to_ordinal(const CharT *label) noexcept {
    return to_ordinal(std::basic_string_view<CharT>{label});
  }

  friend class IndexFactory;
  struct IndexFactoryTag {};

  // this ctor is only used by make_tmp_index and IndexFactory and bypasses
  // check for nontmp index
  Index(const IndexBasis &basis, ordinal_type ordinal, IndexFactoryTag)
      : basis_(&normalized(basis)), ordinal_(ordinal), proto_indices_() {}

  /// @param interned_basis a basis returned by intern()
  Index(const IndexBasis *interned_basis, std::optional<ordinal_type> ordinal,
        IndexFactoryTag)
      : basis_(interned_basis),
        ordinal_(pack_ordinal(ordinal)),
        proto_indices_() {}

  /// @return true if @c index1 is identical to @c index2 , i.e. they belong to
  /// the same space, they have the same label, the same proto-indices (if
  /// any), and the same basis (instance, or none)
  friend bool operator==(const Index &i1, const Index &i2) noexcept {
    return (i1.basis_ == i2.basis_ || i1.basis() == i2.basis()) &&
           (i1.space().attr() != default_space_attr ||
            i1.space().base_key() == i2.space().base_key()) &&
           i1.ordinal_ == i2.ordinal_ &&
           i1.proto_indices() == i2.proto_indices();
  }

  /// @return false if @c index1 is identical to @c index2 , i.e. they belong to
  /// different spaces or they have different labels or they have different
  /// proto-indices (if any) or different bases
  friend bool operator!=(const Index &i1, const Index &i2) noexcept {
    return !(i1 == i2);
  }

  /// @brief The ordering operator

  /// The canonical order of Index objects is
  /// lexicographical, first by qns, then by space, then by ordinal, then by
  /// protoindices (if any), then by basis instance (if any)
  friend std::strong_ordering operator<=>(const Index &i1,
                                          const Index &i2) noexcept {
    using SO = std::strong_ordering;

    const auto i1_Q = i1.space().qns();
    const auto i2_Q = i2.space().qns();
    if (i1_Q != i2_Q) return i1_Q < i2_Q ? SO::less : SO::greater;

    const auto cmp_space = i1.space() <=> i2.space();
    if (cmp_space != SO::equal) return cmp_space;
    if (i1.ordinal_ != i2.ordinal_) {
      return i1.ordinal() < i2.ordinal() ? SO::less : SO::greater;
    } else if (i1.proto_indices() == i2.proto_indices())
      return i1.basis_ == i2.basis_ ? SO::equal : *i1.basis_ <=> *i2.basis_;
    else
      return i1.proto_indices() < i2.proto_indices() ? SO::less : SO::greater;
  }

  static std::shared_ptr<const IndexBasisRegistry>
  obtain_default_index_registry();

  /// @return the interned basis that the default registry knows the space
  /// and instance of @p basis as (see IndexBasisRegistry::resolve()), so that
  /// an Index never holds a basis without the name and the metadata they are
  /// registered with, nor with another's
  /// @throw Exception if @p basis has a name but the default registry does
  /// not name its space and instance, or if IndexBasisRegistry::resolve()
  /// throws
  static const IndexBasis &normalized(const IndexBasis &basis);

  /// moves this index into @p space, keeping its basis instance; resets the
  /// memoized labels
  void rebase(IndexSpace space);

};  // class Index

using IndexSet = container::set<Index, Index::FullLabelCompare>;

/// Checks a set of named (external) indices, i.e. indices that are not summed
/// over: an index depends on its protoindices, so a named index is valid only
/// if its protoindices are named as well.
/// @param named_indices a set of Index objects
/// @throw Exception (see SEQUANT_ENFORCE) if a protoindex of an index of
/// @p named_indices is not in @p named_indices
template <typename Indices>
void enforce_protoindices_named(const Indices &named_indices) {
  for (const Index &idx : named_indices)
    for (const Index &proto : idx.proto_indices())
      SEQUANT_ENFORCE(named_indices.contains(proto),
                      "named index " + toUtf8(idx.full_label()) +
                          " has the protoindex " + toUtf8(proto.full_label()) +
                          ", which is not named");
}

/// Checks the indices of a term: a label names one index, i.e. indices that
/// have one label must have the same protoindices (and so `a_1` and
/// `a_1<i_1>` do not occur together either). Indices are replaced by renaming
/// their protoindices too (see Index::transform), so `a_1<i_1>` and `a_1<i_2>`
/// would become one index where `i_2` is replaced by `i_1`.
/// The label is Index::label(), so it tells a named basis from the own basis
/// of its space (`a_1<i_1>` and `μ̃_1<i_2>` are two labels) and not an unnamed
/// basis instance.
/// @param indices a range of Index objects, by reference
/// @throw Exception (see SEQUANT_ENFORCE) if two indices of @p indices have
/// the same label and different protoindices
template <typename Indices>
void enforce_one_index_per_label(const Indices &indices) {
  static_assert(
      std::is_lvalue_reference_v<decltype(*ranges::begin(indices))>,
      "enforce_one_index_per_label: the range must refer to its indices");
  bool have_proto_indices = false;
  for (const Index &idx : indices)
    if ((have_proto_indices = idx.has_proto_indices())) break;
  if (!have_proto_indices) return;
  container::svector<const Index *> sorted;
  for (const Index &idx : indices) sorted.push_back(&idx);
  // the label is made of the key of the basis and the ordinal, see
  // Index::label()
  std::ranges::sort(sorted, [](const Index *first, const Index *second) {
    if (first->ordinal() != second->ordinal())
      return first->ordinal() < second->ordinal();
    return first->basis().base_key() < second->basis().base_key();
  });
  for (std::size_t i = 1; i < sorted.size(); ++i) {
    const Index &first = *sorted[i - 1];
    const Index &second = *sorted[i];
    SEQUANT_ENFORCE(first.ordinal() != second.ordinal() ||
                        first.basis().base_key() != second.basis().base_key() ||
                        first.proto_indices() == second.proto_indices(),
                    "indices " + toUtf8(first.full_label()) + " and " +
                        toUtf8(second.full_label()) +
                        " have one label and different protoindices");
  }
}
using IndexVec = Index::index_vector;

inline const IndexSpace::Attr Index::default_space_attr{
    IndexSpace::Attr::reserved};
inline const Index Index::null;

void Index::validate_proto_indices() const {
  if constexpr (assert_enabled()) {
    if (!proto_indices_.empty()) {
      SEQUANT_ASSERT(!ranges::contains(proto_indices_, null) &&
                     "Index ctor: null proto index detected");
      if (!symmetric_proto_indices_) {  // if proto indices not symmetric, sort
        // via
        // ptrs
        container::svector<Index const *> vp;
        vp.reserve(proto_indices_.size());
        for (size_t i = 0; i < proto_indices_.size(); ++i)
          vp.push_back(&proto_indices_[i]);
        std::sort(vp.begin(), vp.end(),
                  [](Index const *l, Index const *r) { return *l < *r; });
        SEQUANT_ASSERT(std::adjacent_find(vp.begin(), vp.end(),
                                          [](Index const *l, Index const *r) {
                                            return *l == *r;
                                          }) == vp.end() &&
                       "Index ctor: duplicate proto indices detected");
      } else {  // else search directly
        SEQUANT_ASSERT(
            std::adjacent_find(begin(proto_indices_), end(proto_indices_)) ==
                proto_indices_.end() &&
            "Index ctor: duplicate proto indices detected");
      }
    }
  }
}

void Index::canonicalize_proto_indices() noexcept {
  if (symmetric_proto_indices_)
    std::stable_sort(begin(proto_indices_), end(proto_indices_));
}

/// swap operator helps tracking # of swaps
inline void swap(Index &first, Index &second) noexcept {
  std::swap(first, second);
  detail::count_swap<Index>();
}

/// Generates temporary indices
class IndexFactory {
 public:
  IndexFactory() = default;
  /// @tparam IndexValidator IndexValidator(const Index&) -> bool is valid and
  /// returns true generated index is valid
  /// @param validator a validator for the generated indices
  /// @param min_index start indexing indices for each space with this value;
  /// must be greater than 0; the default is to use Index::min_tmp_index()
  template <typename IndexValidator>
    requires((std::is_invocable_r_v<bool, IndexValidator, const Index &>))
  explicit IndexFactory(IndexValidator validator,
                        size_t min_index = Index::min_tmp_index())
      : min_index_(min_index), validator_(std::move(validator)) {
    SEQUANT_ASSERT(min_index_ > 0);
  }

  /// creates a temporary index in basis @c basis . The label of the
  /// resulting index = basis().base_key() + '_' + temporary
  /// counter.
  /// Each call increments the current tmp counter (see next_tmp_index() ) .
  /// @param basis the IndexBasis
  /// @return a unique temporary index in basis @c basis
  Index make(const IndexBasis &basis) {
    const IndexSpace &space = basis.space();
    Index result;
    bool valid = false;
    do {
      auto counter_it = counters_.begin();
      {  // if don't have a counter for this space
#if SEQUANT_INDEX_THREADSAFE
        std::scoped_lock lock(mutex_);
#endif
        if ((counter_it = counters_.find(space)) == counters_.end()) {
          bool inserted = false;
          std::tie(counter_it, inserted) =
              counters_.emplace(space, min_index_ - 1);
          SEQUANT_ASSERT(inserted);
        }
      }
      result = Index(basis, ++(counter_it->second), Index::IndexFactoryTag{});
      valid = validator_ ? validator_(result) : true;
    } while (!valid);
    return result;
  }

  /// creates a temporary index that inherits the space, basis instance and
  /// protoindices (and whether they are symmetric) of @c idx . The label of
  /// the resulting index = basis().base_key() + '_' + temporary
  /// counter.
  /// Each call increments the current tmp counter (see next_tmp_index() ) .
  /// @param idx an Index object
  /// @return a unique temporary index in space @c space with same protoindices
  /// as @c idx
  Index make(const Index &idx) {
    const auto &space = idx.space();
    Index result;
    bool valid = false;
    do {
      auto counter_it = counters_.begin();
      {  // if don't have a counter for this space
#if SEQUANT_INDEX_THREADSAFE
        std::scoped_lock lock(mutex_);
#endif
        if ((counter_it = counters_.find(space)) == counters_.end()) {
          counters_[space] = min_index_ - 1;
          counter_it = counters_.find(space);
        }
      }
      result = Index(
          Index(idx.basis_, ++(counter_it->second), Index::IndexFactoryTag{}),
          idx.proto_indices(), idx.symmetric_proto_indices());
      valid = validator_ ? validator_(result) : true;
    } while (!valid);
    return result;
  }

 private:
  std::size_t min_index_ = Index::min_tmp_index();
  std::function<bool(const Index &)> validator_ = {};
#if SEQUANT_INDEX_THREADSAFE
  std::mutex mutex_;
  // boost::container::flat_map needs copyable value, which std::atomic is not,
  // so must use std::map
  std::map<IndexSpace, std::atomic<std::size_t>> counters_;
#else
  // until multithreaded skip atomic
  container::map<IndexSpace, std::size_t> counters_;
#endif
};

/// @brief hashing function

/// @param[in] idx a const reference to an Index object
/// @return the hash value of the object referred to by idx
/// @param index_map maps Index to Index
/// @return copy of @p index_map in which the protoindices of each image are
/// replaced by their images in @p index_map ; transforming an Index with the
/// result also renames the protoindices of its image, e.g. for images made by
/// IndexFactory, which keep the original protoindices
template <typename Map>
Map replace_proto_indices_of_images(const Map &index_map) {
  Map result(index_map);
  for (auto &&[from, to] : result) to.transform_proto_indices(index_map);
  return result;
}

inline auto hash_value(const Index &idx) {
  const auto &proto_indices = idx.proto_indices();
  using std::begin;
  using std::end;
  auto val = hash::range(begin(proto_indices), end(proto_indices));
  hash::combine(val, idx.space());
  if (idx.ordinal()) hash::combine(val, idx.ordinal().value());
  if (idx.basis().has_basis_instance()) {
    hash::combine(val, *idx.basis().basis_instance());
  }
  return val;
}

template <typename Container>
auto make_indices(WstrList index_labels = {}) {
  Container result;
  for (const auto &label : index_labels) {
    result.push_back(Index{label});
  }
  return result;
}

/// @return the scalar Field obtained by OR-ing the IndexBasis::field() of the
/// (non-null) indices in @p bra and @p ket: Field::Complex if any of them is
/// over a complex basis, else Field::Real (Complex dominates, C v R = C). This
/// is the "base field" of a tensor with those bra/ket indices -- the field over
/// which its bra<->ket dual pairing is defined.
/// @sa IndexBasis::field, AbstractTensor::_base_field, to_braket_symmetry
template <typename BraRange, typename KetRange>
Field base_field(BraRange bra, KetRange ket) {
  // taken by value: a type-erased any_view (as returned by _bra()/_ket()) is
  // not const-iterable, so we iterate non-const local copies (cheap for views
  // and for the small index containers tensors carry).
  auto has_complex = [](auto &indices) {
    for (Index const &idx : indices)
      if (idx && idx.basis().field() == Field::Complex) return true;
    return false;
  };
  return (has_complex(bra) || has_complex(ket)) ? Field::Complex : Field::Real;
}

/// @brief the basis of the Kramers image of an index over @p basis: the
/// partner space registered in @p isr, with the basis instance kept and
/// resolved against @p isr (a named basis, e.g. the flavoured PAO basis μ̃↑,
/// is an instance over the flavoured particle space a↑, so its image is the
/// registry's entry for that instance over the partner space, μ̃↓)
/// @return the image basis, or nullopt if @p basis's space has no partner
inline std::optional<IndexBasis> kramers_partner_basis(
    const IndexBasis &basis, const IndexBasisRegistry &isr) {
  auto partner = isr.kramers_partner(basis.space());
  if (!partner) return std::nullopt;
  return isr.resolve(IndexBasis{*partner, basis.basis_instance()});
}

/// @brief the Kramers (time-reversal) image of @p idx: same ordinal in the
/// partner space registered in @p isr (basis instance kept, see
/// kramers_partner_basis), proto indices flipped recursively (proto indices
/// without a partner are kept)
/// @return the flipped index, or nullopt if @p idx's space has no partner
inline std::optional<Index> kramers_flipped(const Index &idx,
                                            const IndexBasisRegistry &isr) {
  auto partner = kramers_partner_basis(idx.basis(), isr);
  if (!partner) return std::nullopt;
  if (!idx.has_proto_indices()) return idx.with_basis(*partner);
  Index::index_vector protos;
  for (const auto &p : idx.proto_indices()) {
    auto fp = kramers_flipped(p, isr);
    protos.push_back(fp ? *fp : p);
  }
  return idx.with_basis(*partner, std::move(protos));
}

/// @brief the DEEP Kramers image of @p idx: kramers_flipped when @p idx's
/// space has a partner; otherwise @p idx itself with its proto indices
/// flipped recursively (kramers_flipped leaves a composite of an unflavoured
/// space untouched even when its protos are flavoured -- e.g. a Kramers-union
/// CSV composite a<i↓,j> carrying flavoured pair labels; the deep image is
/// what a whole-expression time-reversal flip needs, so the pair labels inside
/// such a composite follow their plain-slot occurrences)
inline Index kramers_flipped_deep(const Index &idx,
                                  const IndexBasisRegistry &isr) {
  auto partner = kramers_partner_basis(idx.basis(), isr);
  if (!idx.has_proto_indices()) return partner ? idx.with_basis(*partner) : idx;
  Index::index_vector protos;
  for (const auto &p : idx.proto_indices())
    protos.push_back(kramers_flipped_deep(p, isr));
  return idx.with_basis(partner ? *partner : idx.basis(), std::move(protos));
}

/// @brief the time-reversal image of @p idx in a network some of whose
/// indices are their own images (the placeholders of a Kramers-blind
/// erasure): the deep Kramers image (see kramers_flipped_deep), except that
/// an index for which @p held returns true is kept, as a slot and as a proto
/// index
/// @param held callable `bool(const Index&)`
template <typename Held>
Index time_reversal_image(const Index &idx, const IndexBasisRegistry &isr,
                          const Held &held) {
  if (held(idx)) return idx;
  auto partner = kramers_partner_basis(idx.basis(), isr);
  if (!idx.has_proto_indices()) return partner ? idx.with_basis(*partner) : idx;
  Index::index_vector protos;
  for (const auto &p : idx.proto_indices())
    protos.push_back(time_reversal_image(p, isr, held));
  return idx.with_basis(partner ? *partner : idx.basis(), std::move(protos));
}

/// @brief replaces every index of @p ixs by its deep Kramers image (see
/// kramers_flipped_deep) in place; ordinals and order are kept
inline void kramers_flip_deep(Index::index_vector &ixs,
                              const IndexBasisRegistry &isr) {
  for (auto &ix : ixs) ix = kramers_flipped_deep(ix, isr);
}

/// @brief flips every index of @p ixs that has a Kramers partner to its
/// image (see kramers_flipped) in place; ordinals and order are kept
/// @return whether any index was flipped
inline bool kramers_flip(Index::index_vector &ixs,
                         const IndexBasisRegistry &isr) {
  bool flipped = false;
  for (auto &ix : ixs)
    if (auto f = kramers_flipped(ix, isr)) {
      ix = std::move(*f);
      flipped = true;
    }
  return flipped;
}

}  // namespace sequant

#endif  // SEQUANT_INDEX_H
