//
// Created by Eduard Valeyev on 2025-24-07.
//

#ifndef SEQUANT_TENSOR_NETWORK_V3_H
#define SEQUANT_TENSOR_NETWORK_V3_H

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/tensor_network/canonicals.hpp>
#include <SeQuant/core/tensor_network/slot.hpp>
#include <SeQuant/core/tensor_network/typedefs.hpp>
#include <SeQuant/core/tensor_network/vertex.hpp>
#include <SeQuant/core/utility/aggregate.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/range/traits.hpp>
#include <range/v3/view/indirect.hpp>

#include <cstdlib>
#include <functional>
#include <iosfwd>
#include <memory>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

// forward declarations
namespace bliss {
class Graph;
}

namespace sequant {

/// @brief A (non-directed) graph view of a sequence of AbstractTensor objects

/// @note The main role of this is to canonize itself. Since Tensor objects can
/// be connected by multiple Index'es (thus edges are colored), what is
/// canonized is actually the graph of indices (roughly the dual of the tensor
/// graph), with Tensor objects represented by one or more vertices.
class TensorNetworkV3 {
 public:
  /// @return the implementation version of TN
  constexpr static int version() { return 3; }

  // for unit testing only
  friend class TensorNetworkV3Accessor;

  using Origin = SlotType;

  class Vertex {
   public:
    Vertex(Origin origin, std::size_t terminal_idx, std::size_t index_slot,
           Symmetry terminal_symm);

    Origin getOrigin() const;
    std::size_t getTerminalIndex() const;
    std::size_t getIndexSlot() const;
    Symmetry getTerminalSymmetry() const;

    bool operator<(const Vertex &rhs) const;
    bool operator==(const Vertex &rhs) const;

   private:
    Origin origin;
    std::size_t terminal_idx;
    std::size_t index_slot;
    Symmetry terminal_symm;
  };

  // clang-format off
  /// @brief a (hyper)edge in a tensor network

  /// Edge in a TensorNetworkV3 = the Index annotating it +
  /// a list of vertices corresponding to the Tensor index slots it connects
  /// @note this is move-only since using pointers to refer to Index objects
  // clang-format on
  class Edge {
   public:
    Edge() = default;
    Edge(const Edge &) = delete;
    Edge(Edge &&) = default;
    Edge &operator=(const Edge &) = delete;
    Edge &operator=(Edge &&) = default;
    explicit Edge(const Vertex &vertex) : vertices{vertex} {}
    explicit Edge(std::initializer_list<Vertex> vertices) {
      ranges::for_each(vertices,
                       [this](const Vertex &v) { this->connect_to(v); });
    }
    Edge(const Vertex &vertex, const Index *index)
        : vertices{vertex}, index(index) {}
    Edge(std::initializer_list<Vertex> vertices, const Index *index)
        : Edge(vertices) {
      this->index = index;
    }

    Edge &connect_to(const Vertex &vertex) {
      // free Edge
      if (vertices.empty()) {
        vertices.emplace(vertex);
      } else {
        add_vertex(vertex);
      }

      return *this;
    }

    bool operator<(const Edge &other) const {
      if (vertex_count() != other.vertex_count()) {
        // Ensure external indices (edges that are only attached to a tensor on
        // one side) always come before internal ones
        return vertex_count() < other.vertex_count();
      }

      if (!(vertices == other.vertices)) {
        return vertices < other.vertices;
      }

      SEQUANT_ASSERT(index && other.index);
      return index->basis() < other.index->basis();
    }

    bool operator==(const Edge &other) const {
      return vertices == other.vertices;
    }

    /// @param i vertex ordinal
    /// @return const reference to the `i`th Vertex object
    /// @pre `this->size() > i`
    const Vertex &vertex(std::size_t i) const {
      SEQUANT_ASSERT(vertices.size() > i);
      return *(vertices.begin() + i);
    }

    /// @return the number of attached terminals (0 or more)
    std::size_t vertex_count() const { return vertices.size(); }

    const Index &idx() const {
      SEQUANT_ASSERT(index);
      return *index;
    }

   private:
    container::set<Vertex> vertices;
    const Index *index = nullptr;

    /// @param vertex a vertex to be added
    /// @throw Exception if @p vertex is already connected by this
    /// Edge
    void add_vertex(const Vertex &vertex) {
      auto [it, inserted] = this->vertices.emplace(vertex);
      if (!inserted)
        throw Exception(
            "TensorNetworkV3::Edge::add_vertex(v): v is already connected by "
            "this Edge");
    }
  };

  struct Graph {
    /// The type used to encode the color of a vertex. The restriction of this
    /// being as 32-bit integer comes from how BLISS is trying to convert these
    /// into RGB values.
    using VertexColor = std::uint32_t;

    std::unique_ptr<bliss::Graph> bliss_graph;
    std::vector<std::wstring> vertex_labels;
    std::vector<std::optional<std::wstring>> vertex_xlabels;
    std::vector<std::optional<std::wstring>> vertex_texlabels;
    std::vector<VertexColor> vertex_colors;
    std::vector<VertexType> vertex_types;
    container::map<Index, std::size_t> idx_to_vertex;

    /// the Index represented by each vertex of type VertexType::Index; a null
    /// Index for the other vertices
    std::vector<Index> vertex_indices;
    /// whether each vertex is one that automorphism_phase() requires an
    /// automorphism to fix: a tensor core, an aux slot, a protoindex bundle,
    /// or an external index of the network
    std::vector<bool> vertex_fixed_for_phase;
    /// the slot vertices of each bra and each ket bundle of an antisymmetric
    /// tensor that hold an index, in slot order; bundles `2k` and `2k+1` are
    /// the bra and the ket of the same tensor
    std::vector<container::svector<std::size_t, 4>> antisymm_bundles;
    /// for each vertex in antisymm_bundles, its bundle and its position in
    /// that bundle; `{npos, npos}` for the other vertices
    std::vector<std::pair<std::size_t, std::size_t>> antisymm_slots;

    Graph() = default;

    /// Computes the phase that an automorphism of this graph incurs: an
    /// automorphism maps the network onto itself, up to the signs of the
    /// permutations it induces on the slots of antisymmetric bra/ket bundles.
    /// A network with an automorphism of phase -1 is identically zero.
    /// @param aut an automorphism of this graph
    /// @param named_indices indices that @p aut must fix, in addition to the
    ///        external indices of the network; may be null
    /// @return the phase (+1 or -1) of @p aut, or 0 if @p aut moves a tensor,
    ///         an aux slot, a protoindex bundle, an external index or one of
    ///         @p named_indices; such automorphisms are not scored
    int automorphism_phase(const unsigned int *aut,
                           const container::set<Index, Index::FullLabelCompare>
                               *named_indices = nullptr) const;

    std::size_t vertex_to_index_idx(std::size_t vertex) const;
    /// maps vertex ordinal to tensor cluster ordinal
    /// @note usable as bliss::Graph::DotOptions::vertex_to_subgraph
    std::optional<std::size_t> vertex_to_tensor_idx(std::size_t vertex) const;
  };

  TensorNetworkV3(const Expr &expr) {
    if (expr.size() > 0) {
      // Precondition: the subexpressions are iterated as the factors of a
      // single tensor network, which is only meaningful for a Product. Any
      // other aggregate (a Sum, whose summands are independent terms that reuse
      // dummy labels; a Power; etc.) is not a tensor network -- treating its
      // subexpressions as factors would glue unrelated tensors together. Reject
      // up front with a clear diagnostic rather than deep inside create_graph.
      if (!expr.is<Product>()) {
        throw Exception(
            "TensorNetworkV3::TensorNetworkV3: cannot construct a tensor "
            "network "
            "from a non-Product expression -- only a Product (network of "
            "tensor "
            "factors) or a single tensor is a tensor network");
      }
      for (const ExprPtr &subexpr : expr) {
        add_expr(*subexpr);
      }
    } else {
      add_expr(expr);
    }

    init_edges();
  }

  TensorNetworkV3(const ExprPtr &expr) : TensorNetworkV3(*expr) {}

  template <
      typename ExprPtrRange,
      typename = std::enable_if_t<!std::is_base_of_v<ExprPtr, ExprPtrRange> &&
                                  !std::is_base_of_v<Expr, ExprPtrRange>>>
  TensorNetworkV3(const ExprPtrRange &exprptr_range) {
    static_assert(
        std::is_base_of_v<ExprPtr, ranges::range_value_t<ExprPtrRange>>);
    for (const ExprPtr &current : exprptr_range) {
      add_expr(*current);
    }

    init_edges();
  }

  TensorNetworkV3(TensorNetworkV3 &&) noexcept;
  TensorNetworkV3 &operator=(TensorNetworkV3 &&) noexcept;

  /// copy constructor
  /// @warning does not copy edges
  TensorNetworkV3(const TensorNetworkV3 &other);

  /// copy assignment
  /// @warning does not copy edges
  TensorNetworkV3 &operator=(const TensorNetworkV3 &other) noexcept;

  /// @return const reference to the sequence of tensors
  /// @note after invoking TensorNetworkV3::canonicalize() the order of
  /// tensors may be different from that provided as input; use
  /// tensor_input_ordinals() to obtain the input ordinals of
  /// the tensors in the result
  const auto &tensors() const { return tensors_; }

  const auto &tensor_input_ordinals() const { return tensor_input_ordinals_; }

  using NamedIndexSet = container::set<Index, Index::FullLabelCompare>;

  /// @param cardinal_tensor_labels move all tensors with these labels to the
  /// front before canonicalizing indices
  /// @param options see CanonicalizeOptions for the meaning of this
  /// parameter; the default is given by CanonicalizeOptions::default_options()
  /// @return byproduct of canonicalization (e.g. phase); if none, returns
  /// nullptr; Constant 0 if topological canonicalization finds the network
  /// to be zero by symmetry (see Graph::automorphism_phase()), in which case
  /// the tensors are left as they were
  ExprPtr canonicalize(
      const container::vector<std::wstring> &cardinal_tensor_labels = {},
      const CanonicalizeOptions &options =
          CanonicalizeOptions::default_options());

  /// metadata produced by canonicalize_slots()
  struct SlotCanonicalizationMetadata {
    /// list of named indices
    NamedIndexSet named_indices;

    /// type of less-than comparison function for named indices, receives {Index
    /// ptr, its slot type}
    using named_index_compare_t =
        std::function<bool(const std::pair<const Index *, IndexSlotType> &,
                           const std::pair<const Index *, IndexSlotType> &)>;

    /// less-than comparison function for named indices, used for
    /// coarse-grained sorting of named indices,
    /// before sorting to canonical order
    named_index_compare_t named_index_compare;

    /// list of named indices, sorted first by named_index_compare,
    /// then by canonical order; iterators point to named_indices
    container::svector<NamedIndexSet::const_iterator> named_indices_canonical;

    /// canonicalized colored graph, use graph->cmp to compare against another
    /// to detect equivalence
    std::shared_ptr<bliss::Graph> graph;

    [[nodiscard]] size_t hash_value() const;

    [[nodiscard]] inline auto get_index_view() const {
      return named_indices_canonical  //
             | ranges::views::indirect;
    }

    template <typename Cont>
    auto get_indices() const {
      return get_index_view() | ranges::to<Cont>;
    }

    /// if tensor network contains tensors with antisymmetric bra/ket this
    /// reports the phase change due to permutation of slots relative to their
    /// input order
    std::int8_t phase = +1;  // +1 or -1

    /// Kramers (time-reversal) fold byproduct (CanonicalizeSlotsOptions::
    /// fold_kramers): the input ordinals of the tensors whose flavored slots
    /// were flipped to their Kramers partners to give their connected
    /// component its canonical orientation; the accumulated phase is folded
    /// into `phase`
    container::svector<std::size_t> kramers_flipped_tensors;

    /// CanonicalizeSlotsOptions::orient_time_reversal: whether the network
    /// was replaced by its time-reversal image to reach its canonical
    /// orientation; the graph, the named indices and their canonical order
    /// are then those of the image (`phase` is the slot-order parity of the
    /// image; the sign by which the value of the network as given differs
    /// from the time reversal of the value of the image is the caller's)
    bool time_reversed = false;

    /// CanonicalizeSlotsOptions::orient_time_reversal: whether the image of
    /// the network is a renaming of the network itself (its value is its own
    /// image)
    bool self_image = false;

    /// CanonicalizeSlotsOptions::orient_time_reversal: whether the image of
    /// the network IS the network (nothing in it has a flavour to replace);
    /// implies self_image
    bool image_identical = false;
  };

  /// Like canonicalize(), but only use graph-based canonicalization to
  /// produce canonical list of slots occupied by named indices.
  /// This is sufficient to be able to match 2 tensor networks that
  /// differ in anonymous and named indices.
  /// @param cardinal_tensor_labels move all tensors with these labels to the
  /// front before canonicalizing indices
  /// @param named_indices specifies the indices that cannot be renamed, i.e.
  /// their labels are meaningful; default is nullptr, which results in external
  /// indices treated as named indices
  /// @param named_index_compare less-than comparison function for
  /// named indices, used for coarse-grained sorting of named indices,
  /// before sorting to canonical order; the default is to sort
  /// by Index::space()
  /// @param named_index_colors optional per-named-index loop-color map; when
  /// non-null, a named index found here has its DAG-scope loop-color folded
  /// into its graph vertex color so that same-space named indices bound to
  /// different loops are not interchangeable. A null (default) or empty map
  /// leaves the canonicalization at the space-only named coloring.
  /// @return the computed canonicalization metadata
  /// @note equivalent to (and forwards to) the CanonicalizeSlotsOptions
  /// overload; prefer that overload in new code
  SlotCanonicalizationMetadata canonicalize_slots(
      const container::vector<std::wstring> &cardinal_tensor_labels = {},
      const NamedIndexSet *named_indices = nullptr,
      SlotCanonicalizationMetadata::named_index_compare_t named_index_compare =
          default_idxptr_slottype_lesscompare{},
      const tensor_network::NamedIndexColorMap *named_index_colors = nullptr);

  /// @brief options controlling canonicalize_slots()
  struct CanonicalizeSlotsOptions {
    SEQUANT_DESIGNATED_INIT_ONLY;
    /// move all tensors with these labels to the front before canonicalizing
    /// indices
    container::vector<std::wstring> cardinal_tensor_labels = {};
    /// the indices that cannot be renamed, i.e. their labels are meaningful;
    /// nullptr = use the external indices
    const NamedIndexSet *named_indices = nullptr;
    /// less-than comparison for coarse-grained sorting of named indices
    /// before sorting to canonical order. N.B. defaulted to the _declared_
    /// default (default_idxptr_slottype_lesscompare), so a value-initialized
    /// options object exercises the same code path as explicit callers -- a
    /// default-constructed (empty) std::function is replaced by an internal
    /// space-only fallback, a different path
    SlotCanonicalizationMetadata::named_index_compare_t named_index_compare =
        default_idxptr_slottype_lesscompare{};
    /// optional per-named-index loop-color map; when non-null, a named index
    /// found here has its DAG-scope loop-color folded into its graph vertex
    /// color so that same-space named indices bound to different loops are
    /// not interchangeable. A null (default) or empty map leaves the
    /// canonicalization at the space-only named coloring.
    const tensor_network::NamedIndexColorMap *named_index_colors = nullptr;
    /// if true, apply the Kramers (time-reversal) network fold before
    /// canonicalization (see CanonicalizeOptions::fold_kramers); reported
    /// via kramers_flipped_tensors
    bool fold_kramers = false;
    /// if true, the bra and ket slots of every tensor with (anti)symmetric
    /// bra/ket bundles are permuted in place into their canonical order, and
    /// SlotCanonicalizationMetadata::phase reports the parity of exactly
    /// that reorder. The canonical order is then the _named_-index canonical
    /// order (the order of get_indices(): coarse groups by
    /// named_index_compare, canonical vertex ordinal within a group;
    /// anonymous slots after the named ones by vertex ordinal), so a
    /// respelled leaf keeps the space order of its bundles. (Without this
    /// option the phase is relative to the raw canonical vertex order and
    /// nothing is permuted.) Column-symmetric Nonsymm tensors and the
    /// bra<->ket orientation are _not_ touched.
    bool apply_slot_order = false;
    /// if true, the network AS A WHOLE is given its canonical orientation
    /// under time reversal before it is canonicalized (see
    /// orient_time_reversal()); reported via
    /// SlotCanonicalizationMetadata::time_reversed, self_image and
    /// image_identical. For the evaluator's binarizer, which records the
    /// reversal as a transform of the value: no conjugation is spelled. Not
    /// to be combined with fold_kramers or named_index_colors.
    bool orient_time_reversal = false;
    /// with orient_time_reversal: the indices that are their own
    /// time-reversal images (the placeholders of a Kramers-blind erasure, see
    /// eval/kramers_blind.hpp); nullptr = none
    const NamedIndexSet *time_reversal_held = nullptr;
    /// with orient_time_reversal: replaces a tensor by its time-reversal
    /// image where the default (every index that is not held replaced by its
    /// time_reversal_image()) is not the image, returning true; returns false
    /// to leave the tensor to the default
    std::function<bool(AbstractTensor &)> time_reversal_image = {};
  };

  /// @sa canonicalize_slots(const container::vector<std::wstring>&, const
  ///     NamedIndexSet*, SlotCanonicalizationMetadata::named_index_compare_t,
  ///     const tensor_network::NamedIndexColorMap*)
  SlotCanonicalizationMetadata canonicalize_slots(
      CanonicalizeSlotsOptions options);

  /// Factorizes tensor network
  /// @return sequence of binary products; each element encodes the tensors to
  /// be
  ///         multiplied (values >0 refer to the tensors in tensors(),
  ///         values <0 refer to the elements of this sequence. E.g. sequences
  ///         @c {{0,1},{-1,2},{-2,3}} , @c {{0,2},{1,3},{-1,-2}} , @c
  ///         {{3,1},{2,-1},{0,-2}} encode the following respective
  ///         factorizations @c (((T0*T1)*T2)*T3) , @c ((T0*T2)*(T1*T3)) , and
  ///         @c (((T3*T1)*T2)*T0) .
  container::svector<std::pair<long, long>> factorize();

  /// accessor for the Edge object sequence
  /// @return const reference to the sequence container of Edge objects, sorted
  /// by their Index's full label
  /// @sa Edge
  const auto &edges() const {
    // canonicalization discards the edges; rebuild them on demand, as
    // create_graph does
    if (!have_edges_) const_cast<TensorNetworkV3 *>(this)->init_edges();
    return edges_;
  }

  /// @brief Returns a range of external indices, i.e. those indices that do not
  /// connect tensors
  const auto &ext_indices() const {
    if (!have_edges_) const_cast<TensorNetworkV3 *>(this)->init_edges();
    return ext_indices_;
  }

  /// options for generating Graph from an object of this type
  struct CreateGraphOptions {
    SEQUANT_DESIGNATED_INIT_ONLY;
    /// pointer to the set of named indices (ordinarily,
    /// this includes all external indices), which must include the
    /// protoindices of its members (see enforce_protoindices_named());
    /// default is nullptr, which means use all external indices for
    /// named indices
    const NamedIndexSet *named_indices = nullptr;

    /// optional per-named-index loop-color map: when non-null, a named index
    /// found here has its DAG-scope loop-color folded into its vertex color so
    /// that same-space named indices bound to different loops become
    /// distinguishable (used by sliced-value canonical-layout coloring).
    /// A null (default) or empty map leaves coloring byte-identical to the
    /// space-only named coloring.
    const tensor_network::NamedIndexColorMap *named_index_colors = nullptr;

    /// if false, will use same color for all
    /// named indices that have same Index::color(). This is needed to
    /// ignore labels of the external indices, which is the desired behavior
    /// for routine canonicalization that produces results independent of
    /// external slot renamings. In some circumstances where external slots are
    /// to be treated as topologically distinct (e.g. in WickTheorem) need to
    /// set this to true
    bool distinct_named_indices = false;

    /// if false, BraKetSymmetry::Antisymm bundles keep distinct colours so
    /// that no bra/ket interchange, which would carry a sign the caller
    /// cannot record, is admitted. Set by canonicalize_graph(), which
    /// consumes that sign into its phase byproduct; canonicalize_slots(),
    /// which only reports, leaves it false
    bool fold_signed_braket = false;

    /// if false, will not generate the labels
    bool make_labels = true;

    /// if true, will prepend label by vertex ordinal
    bool label_prepend_ordinal = false;

    /// if false, will not generate the xlabels
    bool make_xlabels = false;

    /// callable that maps vertex index to xlabel
    std::function<std::wstring(std::size_t)> xlabel_maker =
        [](std::size_t vertex_ordinal) {
          return std::to_wstring(vertex_ordinal);
        };

    /// if false, will not generate the TeX labels
    bool make_texlabels = true;

    /// if true, will prepend texlabel by vertex ordinal
    bool texlabel_prepend_ordinal = false;

    /// if false, will not generate the Index->vertex map
    bool make_idx_to_vertex = false;
  };
  static CreateGraphOptions make_default_graph_options() { return {}; }

  // clang-format off
  /// @brief converts the network into a Bliss graph whose vertices are indices
  /// and tensor vertex representations
  /// @param[in] options the options for generating the graph
  /// @return The created Graph object

  /// @note Rules for constructing the graph:
  ///   - symmetries are encoded by topology and color
  ///   - vertex is introduced for an index slot or a bundle thereof, an index, and tensors core
  ///     - bundles of slots include:
  ///        - bra (bundle of 1 or more bra index slots)
  ///        - ket
  ///        - particle bundle (column of slots in covariant notation, e.g. a bundle of a bra index slot and ket index slot)
  ///        - protoindex bundle (bundle of index slots attached to an Index)
  ///     - N.B. lack of symmetry between slots and indices (can represent bundles of slots, but not bundles of indices) is due to the fact that index is already a plain index or an index with protoindices (i.e., a collection of plain indices)
  ///     - to create a bundle of objects create the new "bundle" vertex and connect it to each object's vertex
  ///       - if set of n objects has symmetry with respect to permutation described by a particular irrep of S_n the colors of the objects' vertices must be the same (else they are distinguishable)
  ///       - for 2 objects it is not necessary to introduce a bundle vertex, but bundling is often done even for n=1 for the sake of consistency
  ///     - vertices that can be swapped should have the same color
  ///       - indices are colored by their space (not by label/ordinal) + the colors of their protoindices
  ///       - slots and their bundles use custom colors (see below)
  ///
  ///   Consider Tensor as an example:
  ///     - each index slot of a tensor is a vertex (b+k+a such vertices in
  ///     an order-{b,k,a} tensor)
  ///     - bra/ket slot vertices of an antisymmetric/symmetric tensor are
  ///     bundled into bra/ket vertex (2 such vertices); they are subsequently bundleed into a braket vertex (1 such vertex)
  ///     - if Tensor has asymmetric bras/kets each matching
  ///     (corresponding to same particle ordinal) bra/ket slot vertex pair is
  ///     bundleed into a braket vertex
  ///     (max(b,k) such indices)
  ///     - braket vertices bundleed into tensor core vertex
  ///     - bra/ket slot vertices have same color for antisymmetric/symmetric
  ///     tensors
  ///     - for asymmetric bra/ket bra+ket+braket bundles must have same color
  ///     if tensor is particle-symmetric, else
  ///     - for tensors with bra<->ket symmetry matching bra and ket slot
  ///     vertices have identical colors.
  // clang-format on
  Graph create_graph(
      const CreateGraphOptions &options = make_default_graph_options()) const;
  /// @param graph a graph produced by create_graph()
  /// @param aut_hook if nonempty, called with each automorphism generator of
  /// @p graph found by bliss, as `(n, aut)`
  /// @return the canonical labeling of @p graph
  static const unsigned int *canonicalize_graph(
      const Graph &graph,
      const std::function<void(unsigned int, const unsigned int *)> &aut_hook =
          {});

 private:
  /// list of tensors
  /// - before canonicalize(): input
  /// - after canonicalize(): canonical
  container::svector<AbstractTensorPtr> tensors_;
  /// input ordinals of tensors in tensors_
  container::svector<std::size_t> tensor_input_ordinals_;

  container::vector<Edge> edges_;
  bool have_edges_ = false;
  /// ext indices do not connect tensors
  /// sorted by full label of the corresponding value (Index)
  /// N.B. this may contain some indices in pure_proto_indices_ if there are
  /// external indices that depend on them
  NamedIndexSet ext_indices_;
  /// some proto indices may not be in edges_ if they appear exclusively among
  /// proto indices
  /// @note these will need to be processed separately from the rest
  /// to appear as vertices on the graph
  NamedIndexSet pure_proto_indices_;

  /// initializes edges_, ext_indices_, and pure_proto_indices_
  void init_edges();

  /// @brief Kramers (time-reversal) network fold: gives every connected
  /// component of tensors joined by shared flavored indices (slots and proto
  /// indices) ONE orientation. Components containing a named index, a
  /// non-foldable tensor (see kramers_foldable()) are pinned; a free
  /// component is flipped (every flavored index of every member, slot or
  /// proto index, the flavored pair labels of a Kramers-union composite
  /// included, replaced by its Kramers partner, conjugation marker toggled)
  /// iff the flipped
  /// spelling has fewer down-first tensors, ties broken by the sorted
  /// (label, slot flavors) fingerprint (marker-free, so an unmarked flavor
  /// twin of a traced sum orients like the marked flip). Both spellings of a
  /// component thus land on the same orientation.
  /// @param named_indices indices whose flavor is fixed
  /// @return the accumulated phase, (-1)^(#down slots) per flipped tensor,
  ///         and the (sorted) ordinals of the flipped tensors
  /// @note invalidates edges_ if any tensor was flipped
  std::pair<int, container::svector<std::size_t>> kramers_orient(
      const NamedIndexSet &named_indices);

 public:
  /// result of orient_time_reversal()
  struct TimeReversalOrientation {
    bool reversed = false;    ///< the network was replaced by its image
    bool self_image = false;  ///< the image is a renaming of the network
    bool identical = false;   ///< the image is the network itself
  };

  /// @brief gives the network AS A WHOLE its canonical orientation under
  /// time reversal: it is replaced by its image (every tensor by
  /// CanonicalizeSlotsOptions::time_reversal_image, by default every index
  /// that is not held by its time_reversal_image(); no conjugation is
  /// spelled) iff the image has fewer down-first tensors (see
  /// kramers_noncanonical()), ties broken by the sorted flavour keys of the
  /// tensors (see kramers_flavor_key()) and then by the canonical hash of the
  /// network with the named indices named. The rule reads no index label, so
  /// a network and its image, however their indices are named, land on one
  /// orientation.
  ///
  /// The whole network, not the components kramers_orient() treats one by
  /// one: a Kramers-union index joins tensors that share no flavoured index,
  /// and the signs of its half exchanges cancel only if both are reversed.
  /// Whether the tensors have time-reversal images at all is the caller's
  /// concern (see kramers_foldable()).
  /// @param[in,out] named_indices the indices whose labels are meaningful;
  ///        replaced by their images if the network is
  /// @param options supplies the held indices, the image of a tensor, the
  ///        cardinal tensor labels and the named-index comparison of the
  ///        tie-break
  /// @note invalidates the edges if the network was replaced
  TimeReversalOrientation orient_time_reversal(
      NamedIndexSet &named_indices, const CanonicalizeSlotsOptions &options);

  /// @brief replaces every slot index of @p t but those in @p held (nullptr:
  /// none) by its time_reversal_image()
  /// @return whether any slot changed
  static bool time_reverse_slots(AbstractTensor &t, const NamedIndexSet *held);

 private:
  /// Canonicalizes the network graph representation using colored graph
  /// canonicalization
  /// @param named_indices named indices
  /// @param ignore_named_index_labels whether to ignore labels of named
  /// indices, see CanonicalizeOptions for more info
  /// @return The byproduct of canonicalization; Constant 0, with the network
  /// unchanged, if the network has an automorphism of phase -1
  /// @note with @p ignore_named_index_labels the structure of the result does
  /// not depend on the labels of the named indices, but their placement does:
  /// named indices that an automorphism of the network can exchange are placed
  /// in the order of the context's index comparer
  [[nodiscard]] ExprPtr canonicalize_graph(
      const NamedIndexSet &named_indices,
      bool ignore_named_index_labels = true);

  /// Canonicalizes every individual tensor for itself, taking into account only
  /// tensor blocks
  /// @returns The byproduct of the canonicalizations
  ExprPtr canonicalize_individual_tensor_blocks(
      const NamedIndexSet &named_indices);

  /// Canonicalizes every individual tensor for itself
  /// @returns The byproduct of the canonicalizations
  ExprPtr canonicalize_individual_tensors(const NamedIndexSet &named_indices);

  ExprPtr do_individual_canonicalization(
      const TensorCanonicalizer &canonicalizer);

  void add_expr(const Expr &expr) {
    ExprPtr clone = expr.clone();

    auto tensor_ptr = std::dynamic_pointer_cast<AbstractTensor>(clone);
    if (!tensor_ptr) {
      throw Exception(
          "TensorNetworkV3::TensorNetworkV3: tried to add non-tensor to "
          "network");
    }

    tensors_.emplace_back(std::move(tensor_ptr));
    tensor_input_ordinals_.push_back(tensor_input_ordinals_.size());
  }
};

}  // namespace sequant

#endif  // SEQUANT_TENSOR_NETWORK_H
