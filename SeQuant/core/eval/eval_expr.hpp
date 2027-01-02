#ifndef SEQUANT_EVAL_EVAL_EXPR_HPP
#define SEQUANT_EVAL_EVAL_EXPR_HPP

#include <SeQuant/core/binary_node.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/canon_transform.hpp>
#include <SeQuant/core/eval/fwd.hpp>
#include <SeQuant/core/eval/node_batch_annotation.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/complex.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/utility/aggregate.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/external/bliss/graph.hh>

#include <range/v3/algorithm/all_of.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <type_traits>
#include <utility>

namespace sequant {

class Tensor;

///
/// \brief defines types of binary
///        operations that can be performed on two EvalExpr objects.
enum class EvalOp : std::uint8_t {

  ///
  /// \brief Represents the sum of two EvalExpr objects. Such as a tensor plus
  ///        a tensor and a constant plus a constant.
  Sum,

  ///
  /// \brief Represents the product of two EvalExpr objects. Such as tensor
  ///        times a tensor, a constant times a constant, or a tensor times a
  ///        constant
  ///        (in either order).
  Product,

  ///
  /// \brief The real part of a scalar-valued EvalExpr. The IR representation
  ///        is "structurally binary, lexically unary": the node holds the
  ///        inner subtree as its left child and a Constant(1) sentinel as its
  ///        right child (so the FullBinaryNode invariant — every non-leaf has
  ///        both children — is preserved), and evaluation only uses the left
  ///        operand. Re is a projection (not invertible), so unlike the
  ///        conjugation channels it cannot ride in CanonTransform and remains
  ///        an IR node.
  RealPart,

  ///
  /// \brief The imaginary part of a scalar-valued EvalExpr; see RealPart.
  ImagPart,

  ///
  /// \brief Represents the element-wise rational power of one tensor-valued
  ///        EvalExpr object (the evaluation of a TensorPower). Unary like
  ///        RealPart: the left child is the operand subtree and the right
  ///        child is a Constant sentinel holding the rational exponent (see
  ///        power_exponent()). The node's expression is a symmetry-free
  ///        Tensor over the operand's slots; the result is
  ///        operand^exponent, element by element.
  Power,

  ///
  /// \brief Represents the expansion of one EvalExpr object (a summand of a
  ///        broadcast Sum under a result head, see is_valid(const
  ///        ResultExpr&)) over the head modes it lacks. Unary like Power: the
  ///        left child is the operand subtree, a tensor or a scalar, and the
  ///        right child is a Constant(1) sentinel. The node's expression is a
  ///        symmetry-free Tensor over the head's slots and its canon indices
  ///        are the head's indices in slot order; the result is constant
  ///        along every mode the operand lacks and equals the operand along
  ///        the others.
  Broadcast
};

///
/// \return True if \p op is unary, i.e. a node of this type evaluates its left
///         child only and its right child is a sentinel leaf.
///
[[nodiscard]] bool is_unary(EvalOp op) noexcept;

///
/// \brief The ResultType enum.
///
/// \details Represents the type of the result of @c EvalOp on two EvalExpr
///          objects (or, single EvalExpr object if `this->is_primary()`).
///
enum class ResultType : std::uint8_t { Tensor, Scalar };

struct EvalOpSetter;

/// Per-node batching state of an EvalExpr. Almost all nodes carry none of
/// it, hence EvalExpr stores it out of line and only on demand. The inline
/// capacities cover the typical number of batched indices per node.
struct EvalBatchInfo {
  static constexpr std::size_t inline_capacity = 4;
  using mode_vector =
      container::svector<std::pair<Index, BatchModeType>, inline_capacity>;
  using index_vector = container::svector<Index, inline_capacity>;

  mode_vector node_slice_mask{};
  mode_vector batch_loops_opened_here{};
  index_vector sliced_modes{};
  index_vector occurrence_home{};
  std::size_t value_key = 0;
  std::size_t batch_effective_count = 1;
  bool batch_order_aware = false;
};

///
/// \brief The EvalExpr is a building block of binary trees used to evaluate
/// expressions.
///
/// \details The EvalExpr class itself is not a proper node of the binary tree.
/// It is rather a data that a node should hold.
///
class EvalExpr {
 public:
  friend struct EvalOpSetter;
  using index_vector = Index::index_vector;

  ///
  /// \brief Construct an EvalExpr object from a tensor.
  ///
  explicit EvalExpr(Tensor const& tnsr);

  ///
  /// \brief Construct an EvalExpr object from a Constant.
  ///
  explicit EvalExpr(Constant const& c);

  ///
  /// \brief Construct an EvalExpr object from a Variable.
  ///
  explicit EvalExpr(Variable const& v);

  ///
  /// \brief Construct an EvalExpr object from a Power.
  ///
  explicit EvalExpr(Power const& p);

  ///
  /// @param op Evaluation operation resulting to this object.
  /// @param res Evaluation result type that will be produced.
  /// @param expr A SeQuant expression corresponding to @c res.
  /// @param ixs Canonical indices used for annotating the result's modes if @c
  ///            res is tensor type. Possibly empty for non-tensor @c res type.
  /// @param transform The transform from the canonical result that @c hash
  ///                  stands for to the value this object denotes (see
  ///                  canon_transform()); its phase is that of the tensor
  ///                  network canonicalization. Considered for reusing
  ///                  sub-expressions.
  /// @param hash A hash value that is equal for two EvalExpr objects that
  ///             produce the same evaluated result modulo @c transform.
  /// @param connectivity The graph representing the connectivity. May be null
  ///                     to indicate that no graph is present/necessary.
  ///
  EvalExpr(EvalOp op, ResultType res, ExprPtr const& expr, index_vector ixs,
           CanonTransform transform, size_t hash,
           std::shared_ptr<bliss::Graph> connectivity);

  ///
  /// \return Operation type of this expression, or null if this is a primary
  /// expression.
  ///
  [[nodiscard]] const std::optional<EvalOp>& op_type() const noexcept;

  ///
  /// \return The ResultType of the evaluation performed on this node.
  ///
  [[nodiscard]] ResultType result_type() const noexcept;

  ///
  /// \brief Compute the hash value of this EvalExpr object.
  ///
  /// \details The hash value is computed during construction of the object
  ///          by also looking at the hash values of the EvalExpr objects if
  ///          passed.
  ///
  /// \return The hash value of this EvalExpr object.
  ///
  [[nodiscard]] size_t hash_value() const noexcept;

  ///
  /// \return The ExprPtr object that this EvalExpr object holds: for a leaf
  ///         the _stored_ spelling, whose states the decoder took off into
  ///         canon_transform() (a `t⁺{i;a}` leaf holds `t{a;i}`), for an
  ///         internal node its placeholder. See denoted_expr() for the
  ///         spelling the node denotes.
  ///
  [[nodiscard]] ExprPtr expr() const noexcept;

  ///
  /// \return True if this EvalExpr object contains a SeQuant tensor with
  ///         proto-indices, false otherwise.
  ///
  [[nodiscard]] bool tot() const noexcept;

  ///
  /// \return Returns the result of calling to_latex() on the ExprPtr object
  ///         contained by this object.
  ///
  [[nodiscard]] std::wstring to_latex() const noexcept;

  ///
  /// \return The type id of the Expr held by this object.
  ///
  [[nodiscard]] Expr::type_id_type type_id() const noexcept;

  ///
  /// \return True if the ExprPtr held by this object is Tensor and equivalently
  ///         the result of evaluation is tensor.
  ///
  [[nodiscard]] bool is_tensor() const noexcept;

  ///
  /// \return True if the ExprPtr held by this object is scalar (Constant,
  ///         Variable, or Power) and equivalently the result of evaluation
  ///         is scalar.
  ///
  [[nodiscard]] bool is_scalar() const noexcept;

  ///
  /// \return True if ExprPtr held by this object is Constant.
  ///
  [[nodiscard]] bool is_constant() const noexcept;

  ///
  /// \return True if ExprPtr held by this object is Variable.
  ///
  [[nodiscard]] bool is_variable() const noexcept;

  ///
  /// \return True if ExprPtr held by this object is Power.
  ///
  [[nodiscard]] bool is_power() const noexcept;

  ///
  /// \return True if this is a primary expression (i.e. a leaf on expression
  /// tree)
  ///
  [[nodiscard]] bool is_primary() const noexcept;

  ///
  /// \return True if this expression is a product.
  ///
  [[nodiscard]] bool is_product() const noexcept;

  ///
  /// \return True if this expression is a sum.
  ///
  [[nodiscard]] bool is_sum() const noexcept;

  ///
  /// \return True if this expression is an element-wise power (unary) node.
  ///
  [[nodiscard]] bool is_elementwise_power() const noexcept;

  ///
  /// \return True if this expression is a broadcast (unary) node.
  ///
  [[nodiscard]] bool is_broadcast() const noexcept;

  ///
  /// \brief Calls to<Tensor>() on ExprPtr held by this object.
  ///
  /// \return Tensor const&, the stored spelling (see expr()); a leaf's bra
  ///         and ket may be the exchanged ones, so a reader that needs the
  ///         denoted layout uses denoted_expr()
  ///
  [[nodiscard]] Tensor const& as_tensor() const;

  ///
  /// \brief Calls to<Constant>() on ExprPtr held by this object.
  ///
  /// \return Constant const&.
  ///
  [[nodiscard]] Constant const& as_constant() const;

  ///
  /// \brief Calls to<Variable>() on ExprPtr held by this object.
  ///
  /// \return Variable const&
  ///
  [[nodiscard]] Variable const& as_variable() const;

  ///
  /// \brief Calls to<Power>() on ExprPtr held by this object.
  ///
  /// \return Power const&
  ///
  [[nodiscard]] Power const& as_power() const;

  ///
  /// \brief Get the label for this object useful for logging.
  ///
  [[nodiscard]] std::string label() const noexcept;

  ///
  /// \return A string usable as TiledArray annotation if is_tensor() true,
  ///         empty string otherwise.
  ///
  [[nodiscard]] std::string indices_annot() const noexcept;

  ///
  /// \param indices The indices of a tensor, in the order of its modes.
  /// \return A string usable as TiledArray annotation of that tensor: the
  ///         labels of the indices without protoindices, then, after a
  ///         semicolon, of those with protoindices, if any.
  ///
  [[nodiscard]] static std::string indices_annot(index_vector const& indices);

  ///
  /// \return Canonically ordered indices -- non-empty if this object represents
  /// a tensor result.
  ///
  [[nodiscard]] index_vector const& canon_indices() const noexcept;

  ///
  /// \brief Rename-invariant fingerprint of this node's result _layout_: which
  ///        canonical slot each result mode holds, and how the proto bundles
  ///        of the (nested / CSV) modes refer back to those slots.
  ///
  /// \details Two nodes may share an evaluation-cache slot only if the value
  ///          stored for one is, mode for mode, the value the other denotes.
  ///          The node hash and the graph comparison deliberately identify
  ///          nodes across index _renamings_ (that is what makes common
  ///          subexpressions shareable) and across bra<->ket orientation, and
  ///          CanonTransform carries the leftover phase / conjugation /
  ///          bra-ket swap. What none of them carries is a _permutation_ of the
  ///          result modes, so a shared slot whose two users order their modes
  ///          differently hands one of them transposed data -- silently, since
  ///          annotations are just labels.
  ///
  ///          The fingerprint numbers the indices by first occurrence in
  ///          canon_indices() order and hashes (space, id, proto ids) per
  ///          mode, so it is invariant under a consistent renaming but changes
  ///          under any reordering of the modes. The ids of symmetric proto
  ///          indices, which are a set, enter sorted.
  ///
  /// \return the layout fingerprint (computed once, then memoized)
  ///
  [[nodiscard]] std::size_t layout_fingerprint() const noexcept;

  /// the layout fingerprint of a result carrying @p modes (see
  /// layout_fingerprint()); binarize folds it into the node id of every
  /// tensor-valued internal node it builds
  [[nodiscard]] static std::size_t layout_fingerprint_of(
      index_vector const& modes) noexcept;

  ///
  /// \return The canonicalization phase (+1 or -1).
  ///
  [[nodiscard]] std::int8_t canon_phase() const noexcept;

  ///
  /// \return The full canonicalization transform (phase/conj/braket_swap)
  /// mapping this node's cached canonical result to its denoted value.
  ///
  [[nodiscard]] CanonTransform canon_transform() const noexcept;

  /// \return The spelling this node denotes, i.e. the spelling an enclosing
  /// network is built from, whose states color that network's graph. On a
  /// tensor leaf this inverts the state decoding of the leaf constructor: a
  /// `{conj, braket_swap}` transform is the adjoint channel, so the stored
  /// array is spelled through Tensor::adjoint() (bundles exchanged, `⁺`
  /// set); a bare `{conj}` is the real-basis K-conjugation, so it is spelled
  /// through Tensor::kconjugate() (`꙳` set, slots in place); and a leaf
  /// whose state named an array of its own already carries it. On a Variable
  /// or Power leaf it puts the conjugation marker the constructor took off
  /// back on. On every other object this is the identity: the placeholder of
  /// the result of an operation is built in the spelling it denotes and holds
  /// no state, even where it inherits a child's transform, and so is that of
  /// a leaf that stands for an extracted subtree. The phase, a scalar, is
  /// not spelled (see leaf_phase(), and to_expr for the value a leaf
  /// denotes). The result is expr() itself, which must not be mutated, where
  /// there is no state to put back.
  [[nodiscard]] ExprPtr denoted_expr() const;

  ///
  /// \return The transform from the value of expr() to the value this object
  ///         denotes: canon_transform() for a leaf made from a tensor or a
  ///         scalar, whose expr() is its stored spelling; the trivial one for
  ///         every other object, whose expr() is as written (the result of an
  ///         operation, a leaf that stands for an extracted subtree).
  ///
  /// \note A leaf provider serves the array of expr(). For a leaf with a stored
  ///       spelling that is the canonical value hash_value() stands for. A leaf
  ///       that stands for an extracted subtree (see opt::extract_subtrees)
  ///       keeps the canon_transform() of the subtree's root, while the array
  ///       it is served is the value that root denotes, so the canonical value
  ///       is that array under canon_transform(), which is an involution. The
  ///       two cases are told apart by leaf_transform() == canon_transform().
  ///
  [[nodiscard]] CanonTransform leaf_transform() const noexcept;

  ///
  /// \return The sign (+1 or -1) of leaf_transform(), the part of it that
  ///         denoted_expr() does not spell.
  ///
  [[nodiscard]] std::int8_t leaf_phase() const noexcept;

  ///
  /// \return Whether this expression has a connectivity graph
  /// \see connectivity_graph
  ///
  [[nodiscard]] bool has_connectivity_graph() const noexcept;

  ///
  /// \return The graph representing the connectivity of two factors in a
  /// product \note If has_connectivity_graph returns false, this function must
  /// not be called \see has_connectivity_graph
  ///
  [[nodiscard]] const bliss::Graph& connectivity_graph() const noexcept;

  ///
  /// \return A copy of the graph representing the connectivity of two factors
  /// in a product
  ///
  [[nodiscard]] std::shared_ptr<bliss::Graph> copy_connectivity_graph()
      const noexcept;

  ///
  /// \brief Batchable indices the single-term optimizer chose to slice at
  /// this node (its DP `aprime`), each tagged with its \c BatchModeType. Empty
  /// unless set by \c binarize from \c BinarizationOptions::node_batch_axes
  /// (itself populated from \c OptimizeOptions::term_batch_axes by the
  /// optimizer). The runtime batched evaluator slices exactly these indices
  /// at this node.
  ///
  [[nodiscard]] container::svector_base<std::pair<Index, BatchModeType>> const&
  node_slice_mask() const noexcept {
    return batch_info().node_slice_mask;
  }

  ///
  /// \brief Sets the batch modes for this node; see \c node_slice_mask.
  ///
  void set_node_slice_mask(
      container::svector<std::pair<Index, BatchModeType>> modes) {
    assign_batch_field(&EvalBatchInfo::node_slice_mask, std::move(modes));
  }

  ///
  /// \brief Batch loops opened at this node: the subset of \c node_slice_mask()
  /// for which this node is the loop-open site (the outermost node introducing
  /// the physical batch loop), as opposed to a deeper node that only carries
  /// the sliced mode. Empty unless set by \c binarize from
  /// \c NodeBatchAnnotation::opened_here. Unlike \c node_slice_mask() -- which
  /// the runtime consults per node to slice that node's operands, and which the
  /// DP stamps on every carrying node -- this names each physical loop exactly
  /// once, so a consumer reconstructing the enclosing-loop nest (e.g.
  /// \c peak_profile's \c OccurrenceRec::ectx) does not multi-count one loop as
  /// one-per-carrying-node.
  ///
  [[nodiscard]] container::svector_base<std::pair<Index, BatchModeType>> const&
  batch_loops_opened_here() const noexcept {
    return batch_info().batch_loops_opened_here;
  }

  ///
  /// \brief Sets the loop-open modes for this node; see
  /// \c batch_loops_opened_here.
  ///
  void set_batch_loops_opened_here(
      container::svector<std::pair<Index, BatchModeType>> modes) {
    assign_batch_field(&EvalBatchInfo::batch_loops_opened_here,
                       std::move(modes));
  }

  ///
  /// \return true iff this node is produced at the root scope whatever loops
  /// are opened above it (\c NodeBatchAnnotation::root_scope): the loops of
  /// its ancestors do not enclose it or its subtree.
  ///
  [[nodiscard]] bool root_scope() const noexcept { return root_scope_; }

  /// \brief Sets \c root_scope.
  void set_root_scope(bool v) noexcept { root_scope_ = v; }

  ///
  /// \brief Canonical batch modes that slice this node in every occurrence
  /// (the cross-occurrence meet; see \c stamp_lifetime_masks). Empty =>
  /// all-full (block-agnostic, run-scope). Proto-aware: a composite slot
  /// contributes its proto indices. Set by \c stamp_lifetime_masks; empty by
  /// default (off path).
  ///
  [[nodiscard]] container::svector_base<Index> const& sliced_modes()
      const noexcept {
    return batch_info().sliced_modes;
  }

  ///
  /// \brief Sets the cross-occurrence sliced-mode mask; see \c sliced_modes.
  ///
  void set_sliced_modes(container::svector<Index> m) {
    assign_batch_field(&EvalBatchInfo::sliced_modes, std::move(m));
  }

  ///
  /// \brief Whether this node's sliced-mode mask is empty (all modes full /
  /// block-agnostic). Equivalent to \c sliced_modes().empty().
  ///
  [[nodiscard]] bool mask_all_full() const noexcept {
    return sliced_modes().empty();
  }

  ///
  /// \brief The batch modes that slice this occurrence of the node: the loops
  /// opened at or above it that live on its own result slots. The value's
  /// home in the table-driven engine ("Loop identity and value identity",
  /// \c home_scope / \c value_key_of), stamped per occurrence by \c
  /// stamp_occurrence_homes -- not the cross-occurrence meet (\c
  /// sliced_modes), which folds occurrences by node identity and by label and
  /// serves the forest-descent path's residency. Empty = whole.
  ///
  [[nodiscard]] container::svector_base<Index> const& occurrence_home()
      const noexcept {
    return batch_info().occurrence_home;
  }

  /// \brief Sets this occurrence's home; see \c occurrence_home.
  void set_occurrence_home(container::svector<Index> m) {
    assign_batch_field(&EvalBatchInfo::occurrence_home, std::move(m));
  }

  ///
  /// \brief This occurrence's value key ("Loop identity and value identity"):
  /// node id + (position, loop slot) of every home-sliced position + the
  /// operands' keys, stamped by \c compute_dag_boulevard once loop instances
  /// are numbered; 0 = not stamped (\c value_key_of then falls back to the
  /// structural key).
  ///
  [[nodiscard]] std::size_t value_key() const noexcept {
    return batch_info().value_key;
  }

  /// \brief Sets this occurrence's value key; see \c value_key.
  void set_value_key(std::size_t k) {
    assign_batch_field(&EvalBatchInfo::value_key, k);
  }

  ///
  /// \brief Whether this \c Sum node's result should be accumulated in place
  /// into its left operand rather than materialized as a fresh value. Set by
  /// \c binarize on the accumulation-chain \c Sum nodes produced when an
  /// N-ary \c Sum is folded into binary \c Sum nodes: for a chain
  /// `(((t1+t2)+t3)+t4)`, every binary \c Sum's left operand is the running
  /// accumulator (the chain seed or a prior chain \c Sum), so every chain
  /// \c Sum is marked \c true. Never set based on the right operand.
  /// Default \c false (off path, behavior-neutral).
  ///
  [[nodiscard]] bool accumulate_in_place() const noexcept {
    return accumulate_in_place_;
  }

  ///
  /// \brief Sets the in-place accumulation flag; see \c accumulate_in_place.
  ///
  void set_accumulate_in_place(bool v) noexcept { accumulate_in_place_ = v; }

  ///
  /// \brief Whether this node is the root of an equation inlined by
  /// binarize(std::span<const ResultExpr>, const BinarizationOptions&): its
  /// payload is the (renamed) head of that equation, and a consumer's factor
  /// collection treats it as one factor instead of descending into it, so the
  /// head's layout and symmetry are what the consumer contracts with. Not part
  /// of the hash. Default \c false, also for the root of a top-level tree,
  /// except for an alias equation such as `E = ℓ` whose whole rhs is one
  /// inlined definition: its root is that definition's root and keeps the
  /// flag, harmlessly, since no product encloses it.
  ///
  [[nodiscard]] bool is_equation_boundary() const noexcept {
    return equation_boundary_;
  }

  ///
  /// \brief Sets the equation-boundary flag; see \c is_equation_boundary.
  ///
  void set_equation_boundary(bool v) noexcept { equation_boundary_ = v; }

  ///
  /// \brief Emitted effective use count of this contraction node: the number of
  /// times its value is (re)referenced across the enclosing batch loops it does
  /// not carry. \c 1 (the default and the order-blind / off-path value) means
  /// the node is used once (no across-loop reuse). See
  /// \c NodeBatchAnnotation::effective_count.
  ///
  [[nodiscard]] std::size_t batch_effective_count() const noexcept {
    return batch_info().batch_effective_count;
  }

  ///
  /// \brief Whether the order-aware cost model emitted this node -- the
  /// per-level placement order-aware gate. \c false (default, off path) means
  /// the node is never hoisted. See
  /// \c NodeBatchAnnotation::order_aware.
  ///
  [[nodiscard]] bool batch_order_aware() const noexcept {
    return batch_info().batch_order_aware;
  }

  ///
  /// \brief Sets the order-aware placement gate; see \c batch_order_aware.
  ///
  void set_batch_order_aware(bool v) {
    assign_batch_field(&EvalBatchInfo::batch_order_aware, v);
  }

  ///
  /// \brief Sets the effective use count; see \c batch_effective_count.
  ///
  void set_batch_effective_count(std::size_t count) {
    assign_batch_field(&EvalBatchInfo::batch_effective_count, count);
  }

 protected:
  std::optional<EvalOp> op_type_ = std::nullopt;

  ResultType result_type_;

  CanonTransform canon_transform_{};

  /// See \c accumulate_in_place.
  bool accumulate_in_place_ = false;

  /// See \c is_equation_boundary.
  bool equation_boundary_ = false;

  /// See \c root_scope.
  bool root_scope_ = false;

  /// Whether expr_ is the stored spelling that a leaf constructor made of the
  /// tensor or scalar this was constructed from, with what it took off on
  /// canon_transform_; see \c leaf_transform and \c denoted_expr.
  bool respelled_ = false;

  ExprPtr expr_;

  index_vector canon_indices_;
  mutable std::optional<std::size_t> layout_fingerprint_;

  /// folds layout_fingerprint() into hash_value_ for a tensor-valued node;
  /// called once canon_indices_ is final (see the definition)
  void fold_layout_into_hash() noexcept;

  size_t hash_value_;

  std::shared_ptr<bliss::Graph> connectivity_;

  /// Copyable owner of the lazily allocated EvalBatchInfo; null while all
  /// batching state has its default value.
  class BatchInfoPtr {
   public:
    BatchInfoPtr() = default;
    BatchInfoPtr(const BatchInfoPtr& other)
        : ptr_(other.ptr_ ? std::make_unique<EvalBatchInfo>(*other.ptr_)
                          : nullptr) {}
    BatchInfoPtr(BatchInfoPtr&&) noexcept = default;
    BatchInfoPtr& operator=(const BatchInfoPtr& other) {
      if (this != &other) {
        ptr_ =
            other.ptr_ ? std::make_unique<EvalBatchInfo>(*other.ptr_) : nullptr;
      }
      return *this;
    }
    BatchInfoPtr& operator=(BatchInfoPtr&&) noexcept = default;

    const EvalBatchInfo* get() const noexcept { return ptr_.get(); }
    EvalBatchInfo& get_or_create() {
      if (!ptr_) ptr_ = std::make_unique<EvalBatchInfo>();
      return *ptr_;
    }

   private:
    std::unique_ptr<EvalBatchInfo> ptr_;
  };

  /// @return the batching state, or its defaults if none was ever set
  const EvalBatchInfo& batch_info() const noexcept;

  /// Moves the elements of @p values into the container @p field; the
  /// batching state is allocated only if @p values is non-empty (the default
  /// is empty).
  template <typename Container, typename Values>
    requires(!std::is_arithmetic_v<Container>)
  void assign_batch_field(Container EvalBatchInfo::*field, Values&& values) {
    if (values.empty() && !batch_.get()) return;
    (batch_.get_or_create().*field)
        .assign(std::make_move_iterator(values.begin()),
                std::make_move_iterator(values.end()));
  }

  /// Sets the scalar @p field to @p value; the batching state is allocated only
  /// if @p value differs from the default.
  template <typename T>
  void assign_batch_field(T EvalBatchInfo::*field, T value)
    requires std::is_arithmetic_v<T>
  {
    if (!batch_.get() && value == batch_info().*field) return;
    batch_.get_or_create().*field = value;
  }

  /// See \c node_slice_mask, \c batch_loops_opened_here, \c sliced_modes,
  /// \c occurrence_home, \c value_key, \c batch_effective_count and
  /// \c batch_order_aware.
  BatchInfoPtr batch_;
};

struct EvalOpSetter {
  /// \note the result of an operation has no leaf transform
  void set(EvalExpr& expr, EvalOp op) {
    expr.op_type_ = op;
    expr.respelled_ = false;
  }
  void reset(EvalExpr& expr) { expr.op_type_ = std::nullopt; }
};

struct BinarizationOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Whether to merge indices of intermediate tensors into a single list
  /// (stored as aux indices) instead of retaining the bra, ket and aux
  /// separation
  bool merge_indices = false;

  /// Per-contraction-node sliced-sets (RPN / post-order, left-first) to stamp
  /// onto the produced tree's Product (contraction) nodes; typically set from
  /// the corresponding entry of \c OptimizeOptions::term_batch_axes for the
  /// summand being binarized. Empty (default) => no stamping, no behavior
  /// change. See \c EvalExpr::node_slice_mask.
  container::vector<NodeBatchAnnotation> node_batch_axes = {};
};

namespace meta {

namespace detail {
template <typename, typename = void>
constexpr bool is_eval_expr{};

template <typename T>
constexpr bool
    is_eval_expr<T, std::enable_if_t<std::is_convertible_v<T, EvalExpr>>>{true};

template <typename, typename = void>
constexpr bool is_eval_node{};

template <typename T>
constexpr bool
    is_eval_node<FullBinaryNode<T>, std::enable_if_t<is_eval_expr<T>>>{true};

}  // namespace detail

///
/// \brief A type satisfies eval_expr if it is convertible to EvalExpr.
/// \see   EvalExpr
///
template <typename T>
concept eval_expr = detail::is_eval_expr<T>;

///
/// \brief A type satisfies eval_node if it is a FullBinaryNode of a type
///        that satisfies the eval_expr concept.
///
template <typename T>
concept eval_node = detail::is_eval_node<std::remove_cvref_t<T>>;

///
/// \brief Satisfied by a range type of eval_node objects.
///
template <typename Rng>
concept eval_node_range =
    std::ranges::range<Rng> && eval_node<std::ranges::range_value_t<Rng>>;

///
/// \brief Satisfied by a type with a method named `annot` that returns
///        a non-void type.
///
template <typename T>
concept has_annot = requires(T t) {
  t.annot();
  requires !std::is_void_v<decltype(t.annot())>;
};

///
/// \brief Satisfied by an eval_node whose dereferenced type satisfies the
///        has_annot method.
/// \example
///          * `static_assert(!meta::can_evaluate<EvalNode<EvalExpr>>)`
///          * `static_assert(meta::can_evaluate<EvalNodeTA>)` (where EvalNodeTA
///            is defined in backends/tiledarray/eval_expr.hpp)
///
template <typename T>
concept can_evaluate = eval_node<T> && requires(T n) {
  { *n } -> has_annot;
};

///
/// \brief Satisfied by a range type of objects satisfying can_evaluate.
///
template <typename Rng>
concept can_evaluate_range =
    std::ranges::range<Rng> && can_evaluate<std::ranges::range_value_t<Rng>>;

///
/// \brief \tparam F is a leaf node evaluator of type \tparam Node if
///        an object (a function object) of type \tparam F returns ResultPtr
///        when called with the single argument of const ref type to
///        \tparam Node and the \tparam Node satisfies can_evaluate.
///
template <typename Node, typename F>
concept leaf_node_evaluator =
    can_evaluate<Node> && requires(F f, Node const& n) {
      { f(n) } -> std::same_as<ResultPtr>;
    };

/// true if a leaf evaluator of type \tparam F declares that it supplies
/// every leaf tensor in the form that the variances of its slots
/// (Tensor::slot_variances()) call for, e.g. the inverse of the overlap for
/// an overlap with two contravariant slots. Evaluation asks a leaf evaluator
/// that does not declare this for no such leaf. Declared by wrapping the
/// evaluator with variance_aware(), or by specializing this for its type
/// (before the type is first used for evaluation). A const or reference
/// type, and a std::reference_wrapper, declare what the type they refer to
/// does; any other wrapper, e.g. a std::function, declares nothing.
template <typename F>
inline constexpr bool variance_aware_leaf_evaluator = false;
template <typename F>
  requires(!std::same_as<F, std::remove_cvref_t<F>>)
inline constexpr bool variance_aware_leaf_evaluator<F> =
    variance_aware_leaf_evaluator<std::remove_cvref_t<F>>;
template <typename F>
inline constexpr bool variance_aware_leaf_evaluator<std::reference_wrapper<F>> =
    variance_aware_leaf_evaluator<F>;

}  // namespace meta

/// A leaf evaluator that forwards to another and declares for it that it is
/// meta::variance_aware_leaf_evaluator. Made by variance_aware().
template <typename F>
class VarianceAwareLeafEvaluator {
 public:
  explicit VarianceAwareLeafEvaluator(F evaluator)
      : evaluator_(std::move(evaluator)) {}

  template <typename Node>
    requires meta::leaf_node_evaluator<Node, F const&>
  ResultPtr operator()(Node const& node) const {
    return evaluator_(node);
  }

 private:
  F evaluator_;
};

namespace meta {
template <typename F>
inline constexpr bool
    variance_aware_leaf_evaluator<VarianceAwareLeafEvaluator<F>> = true;
}  // namespace meta

/// \param evaluator a leaf evaluator that reads the slot variances of the leaf
///        tensors it is asked for; held by value
/// \return \p evaluator , declared to be
///         meta::variance_aware_leaf_evaluator
template <typename F>
VarianceAwareLeafEvaluator<std::remove_cvref_t<F>> variance_aware(
    F&& evaluator) {
  return VarianceAwareLeafEvaluator<std::remove_cvref_t<F>>(
      std::forward<F>(evaluator));
}

namespace detail {
/// \return \p evaluator behind the type-erased interface \tparam Erased ,
/// e.g. a std::function, declared to be meta::variance_aware_leaf_evaluator
/// if \tparam F is
template <typename Erased, typename F>
auto erase_leaf_evaluator(F const& evaluator) {
  if constexpr (meta::variance_aware_leaf_evaluator<F>)
    return variance_aware(Erased{evaluator});
  else
    return Erased{evaluator};
}

/// \throw Exception if \p leaf is a tensor with a specified slot variance;
/// called for a leaf evaluator that is not
/// meta::variance_aware_leaf_evaluator
void reject_slot_variances(EvalExpr const& leaf);

/// the definitions a system binarization inlines; see
/// binarize(std::span<const ResultExpr>, const BinarizationOptions&)
struct InlineContext;
}  // namespace detail

namespace impl {

/// \param node_counter Running left-first-post-order count of contraction
///        (Product) nodes constructed so far, threaded by reference through
///        the whole recursive descent for one top-level \c binarize call, so
///        it can be checked against \c opts.node_batch_axes.size() by the
///        caller. Must be the same counter object across the entire call
///        tree of a single top-level invocation; do not reset per subtree.
/// \param inline_ctx the definitions to inline into the leaves of the
///        expression; null for none
FullBinaryNode<EvalExpr> binarize(ExprPtr const&, IndexSet const& uncontract,
                                  const BinarizationOptions& opts,
                                  std::size_t& node_counter,
                                  detail::InlineContext* inline_ctx = nullptr);

/// The head-aware binarization behind binarize(ResultExpr const&, ...):
/// binarizes the rhs with the head's indices uncontracted, wrapping each
/// short summand of a broadcast Sum in an EvalOp::Broadcast node, and stamps
/// the root with the head.
/// \param node_counter see binarize(ExprPtr const&, ...) above
/// \param inline_ctx see binarize(ExprPtr const&, ...) above
FullBinaryNode<EvalExpr> binarize(ResultExpr const& res,
                                  const BinarizationOptions& opts,
                                  std::size_t& node_counter,
                                  detail::InlineContext* inline_ctx = nullptr);

/// The non-template part of
/// binarize(std::span<const ResultExpr>, const BinarizationOptions&)
/// \param[out] consumed see InlinedSystem::consumed
container::svector<FullBinaryNode<EvalExpr>> binarize_system(
    std::span<const ResultExpr> system, const BinarizationOptions& opts,
    container::svector<bool>& consumed);
}  // namespace impl

///
/// \brief A type alias for the types that satisfy the eval_node concept.
///
template <meta::eval_expr T>
using EvalNode = FullBinaryNode<T>;

namespace detail {
/// \return \p tree with every payload converted to \c ExprT
template <typename ExprT>
  requires std::is_constructible_v<ExprT, EvalExpr>
FullBinaryNode<ExprT> to_eval_node(FullBinaryNode<EvalExpr>&& tree) {
  if constexpr (std::is_same_v<ExprT, EvalExpr>)
    return std::move(tree);
  else
    return transform_node(std::move(tree),
                          [](auto&& val) { return ExprT{val}; });
}
}  // namespace detail

static_assert(meta::eval_node<EvalNode<EvalExpr>>);
static_assert(!meta::can_evaluate<EvalNode<EvalExpr>>);

/// Creates a binary tree for evaluation.
/// @param expr an expression to binarize
/// @param external additional external (uncontracted) indices; only needed for
///        indices that appear more than once in @p expr (i.e., hyperindices)
///        but should not be contracted. Indices appearing once are
///        automatically treated as external.
///
/// @deprecated The root EvalExpr's tensor has a positional bra/ket split: each
///        surviving external ends up in whichever bra/ket slot it occupied in
///        its source factor (see eval_expr.cpp ~ "target_indices" lambda).
///        For terms equivalent under bra<->ket-swap, this can yield a head
///        with an unconventional bra/ket layout (e.g., 3:1 for a CCSD T2
///        residual) that breaks downstream code reading the result tensor by
///        slot position. Prefer the ResultExpr overload, which lets the
///        caller declare the head's bra/ket layout explicitly via the LHS
///        and is space/convention-agnostic in the IR.
///
/// @sa binarize(ResultExpr const&)
template <typename ExprT = EvalExpr>
  requires std::is_constructible_v<ExprT, EvalExpr>
[[deprecated(
    "binarize(ExprPtr) builds the eval-tree head's bra/ket from external "
    "slot positions in the source factors and can yield an unconventional "
    "layout (e.g. T2 residual head 3:1 instead of 2:2). Use "
    "binarize(ResultExpr) and supply the desired head as the "
    "LHS.")]] FullBinaryNode<ExprT>
binarize(ExprPtr const& expr, IndexSet const& external = {},
         const BinarizationOptions& opts = {}) {
  SEQUANT_ASSERT(
      ranges::all_of(external, [](const auto& idx) { return idx.nonnull(); }));
  std::size_t node_counter = 0;
  auto tree = impl::binarize(expr, external, opts, node_counter);
  // A non-empty opts.node_batch_axes means the caller expects every entry to
  // be consumed by exactly one contraction node, in the same left-first
  // post-order the optimizer emitted them in (see PeakBatchedModel::
  // reconstruct_batched_modes and single_term_opt's Product-building loop). A
  // count mismatch means the optimizer's and binarize's post-orders diverged --
  // fail loudly rather than silently stamp the wrong nodes.
  if (!opts.node_batch_axes.empty()) {
    SEQUANT_ASSERT(node_counter == opts.node_batch_axes.size());
  }
  return detail::to_eval_node<ExprT>(std::move(tree));
}

/// Creates a binary tree for evaluation from a ResultExpr.
/// External indices are deduced from @p res (its non-null slots). Each
/// summand of a broadcast Sum on the rhs (see is_valid(const ResultExpr&))
/// that lacks some of the head's indices becomes an EvalOp::Broadcast node
/// over the head's indices.
/// @throw Exception if a summand of a Sum on the rhs lacks an aux index of
///        the head
template <typename ExprT = EvalExpr>
  requires std::is_constructible_v<ExprT, EvalExpr>
FullBinaryNode<ExprT> binarize(ResultExpr const& res,
                               const BinarizationOptions& opts = {}) {
  std::size_t node_counter = 0;
  auto tree = impl::binarize(res, opts, node_counter);
  // see binarize(ExprPtr const&, ...)
  if (!opts.node_batch_axes.empty()) {
    SEQUANT_ASSERT(node_counter == opts.node_batch_axes.size());
  }
  return detail::to_eval_node<ExprT>(std::move(tree));
}

/// The evaluation trees of a system of ResultExprs, see
/// binarize(std::span<const ResultExpr>, const BinarizationOptions&)
template <typename ExprT = EvalExpr>
struct InlinedSystem {
  /// one tree per equation, in input order
  container::svector<FullBinaryNode<ExprT>> trees;
  /// true for an equation whose head another equation inlined
  container::svector<bool> consumed;

  /// \return the trees of the equations no other equation inlined, in input
  ///         order
  auto roots() const {
    container::svector<std::reference_wrapper<const FullBinaryNode<ExprT>>>
        result;
    for (std::size_t k = 0; k != trees.size(); ++k)
      if (!consumed[k]) result.emplace_back(trees[k]);
    return result;
  }
};

/// Creates the evaluation trees of a system of equations, inlining each
/// definition into its uses.
///
/// A Tensor leaf whose label, core states, bra/ket/aux ranks and per-slot index
/// spaces, proto-index counts and variances match the head of an equation, or
/// match it with bra and ket swapped if the head is bra-ket symmetric
/// (BraKetSymmetry::Symm), and a Variable leaf whose label and conjugated state
/// match a scalar head, is replaced by that equation's tree, binarized as by
/// binarize(ResultExpr const&) after renaming the head's indices to the leaf's
/// and the other indices of its rhs to fresh ones. The subtree enters the
/// consumer as one factor; its root carries the (renamed) head. Definitions
/// inline recursively and may appear in any order.
/// A leaf that differs from every head with its label in the space or the
/// variance of a slot is another block of the tensor and stays a leaf.
/// @param system the equations; every head must be labelled
/// @param opts the options of every equation; \c opts.node_batch_axes must
///        be empty: it annotates the nodes of a single term, so stamp the
///        returned trees instead
/// @throw Exception if \c opts.node_batch_axes is not empty, a head is
///        unlabelled, two equations share a label and a shape (for a bra-ket
///        symmetric head, also with bra and ket swapped), a matching
///        leaf declares symmetries (a Variable leaf: a conjugation parity)
///        different from its head's, a leaf spells the conjugate or the
///        adjoint of a head, a scalar head is the base of a scalar Power, a
///        leaf spells with bra and ket swapped a head for which the exchange
///        costs a conjugation or a sign (BraKetSymmetry::Conjugate,
///        BraKetSymmetry::AntiConjugate, BraKetSymmetry::Antisymm), or a
///        definition reaches its own head
template <typename ExprT = EvalExpr>
  requires std::is_constructible_v<ExprT, EvalExpr>
InlinedSystem<ExprT> binarize(std::span<const ResultExpr> system,
                              const BinarizationOptions& opts = {}) {
  InlinedSystem<ExprT> result;
  for (auto&& tree : impl::binarize_system(system, opts, result.consumed))
    result.trees.emplace_back(detail::to_eval_node<ExprT>(std::move(tree)));
  return result;
}

///
/// \return The exponent of the element-wise power node \p node, read off its
///         Constant sentinel right child.
/// \pre \p node is an EvalOp::Power node
///
rational power_exponent(meta::eval_node auto const& node) {
  SEQUANT_ASSERT(!node.leaf() && node->op_type() == EvalOp::Power);
  auto const value = node.right()->as_constant().value();
  SEQUANT_ASSERT(value.imag() == 0);
  return value.real();
}

///
/// \return The sign (+1 or -1) by which the value of the EvalOp::Power node
///         @p node differs from the power of the expression its base is read
///         as: the spelling a leaf denotes (see EvalExpr::denoted_expr), which
///         lacks the leaf's sign (see EvalExpr::leaf_phase), and the value as
///         written of any other base.
///
std::int8_t power_phase(meta::eval_node auto const& node) {
  SEQUANT_ASSERT(node->op_type() == EvalOp::Power);
  auto const& base = node.left();
  // the node carries the sign of its base to the exponent
  return base.leaf() && base->leaf_phase() != 1 ? node->canon_phase()
                                                : std::int8_t{1};
}

///
/// Converts an `EvalExpr` to `ExprPtr`, passing the expression of every
/// terminal through @p leaf_map.
///
/// The result is the value of @p node as written. A leaf stores the array a
/// provider serves, with the states and the canonicalization sign the leaf
/// constructor took off on its transform, so it contributes the spelling it
/// denotes (EvalExpr::denoted_expr: `t⁺{i;a}` for the leaf storing `t{a;i}`
/// under `{conj, braket_swap}`, `x꙳` for a Variable under `{conj}`) times its
/// sign (EvalExpr::leaf_phase). The transform of any other node is not
/// spelled: what the node computes from the values its operands denote is the
/// value it denotes.
///
/// An inlined equation below @p node (see EvalExpr::is_equation_boundary) is a
/// terminal: it contributes its head, not its rhs; @p node itself, boundary or
/// not, is always expanded.
///
/// @param leaf_map Callable mapping the expression of a terminal (the spelling
/// a leaf denotes, the head of an inlined equation) to the expression that
/// shall represent it in the result. It must not mutate its argument as that
/// can be shared with @p node.
///
template <typename LeafMap>
  requires std::is_invocable_r_v<ExprPtr, LeafMap&, ExprPtr const&>
ExprPtr to_expr(meta::eval_node auto const& node, LeafMap&& leaf_map) {
  auto const op = node->op_type();
  auto const& evxpr = *node;

  // the expression of @c phase times @c e
  auto const signed_expr = [](std::int8_t phase, ExprPtr e) -> ExprPtr {
    return phase == 1 ? e : ex<Constant>(phase) * e;
  };

  if (node.leaf())
    return signed_expr(evxpr.leaf_phase(), leaf_map(evxpr.denoted_expr()));

  auto const child = [&leaf_map](auto const& c) {
    return c->is_equation_boundary() ? leaf_map(c->expr())
                                     : to_expr(c, leaf_map);
  };

  if (op == EvalOp::RealPart) return ex<RealPart>(child(node.left()));
  if (op == EvalOp::ImagPart) return ex<ImagPart>(child(node.left()));

  if (op == EvalOp::Power) {
    auto const& base = node.left();
    return signed_expr(
        power_phase(node),
        pow(base.leaf() ? leaf_map(base->denoted_expr()) : child(base),
            power_exponent(node)));
  }

  // the broadcast is implied by the Sum under a head that holds the node
  if (op == EvalOp::Broadcast) return child(node.left());

  if (op == EvalOp::Product) {
    auto prod = Product{};

    // the sign of a leaf goes into the scalar of the product
    for (auto const* c : {&node.left(), &node.right()}) {
      if (c->leaf())
        prod.append((*c)->leaf_phase(), leaf_map((*c)->denoted_expr()),
                    Product::Flatten::No);
      else
        prod.append(1, child(*c), Product::Flatten::No);
    }

    SEQUANT_ASSERT(!prod.empty());

    if (prod.size() == 1 && prod.factor(0)->is<Product>()) {
      // a product times a scalar: one product, of both scalars
      auto const& inner = prod.factor(0)->as<Product>();
      return ex<Product>(Product{prod.scalar() * inner.scalar(), inner.begin(),
                                 inner.end(), Product::Flatten::No});
    } else {
      return ex<Product>(std::move(prod));
    }

  } else {
    SEQUANT_ASSERT(op == EvalOp::Sum && "unsupported operation type");
    // Collect the operands of the entire chain of sums, since Sum flattens
    // (and thereby copies) its summands on construction; an inlined equation
    // ends the chain
    container::svector<ExprPtr> summands;
    auto collect = [&](const auto& current, const auto& self) -> void {
      if (!current.leaf() && current->op_type() == EvalOp::Sum &&
          !current->is_equation_boundary()) {
        self(current.left(), self);
        self(current.right(), self);
      } else {
        summands.push_back(child(current));
      }
    };
    collect(node.left(), collect);
    collect(node.right(), collect);

    return ex<Sum>(Sum(summands.begin(), summands.end()));
  }
}

///
/// Converts an `EvalExpr` to `ExprPtr`.
///
ExprPtr to_expr(meta::eval_node auto const& node) {
  return to_expr(node, std::identity{});
}

/// \brief The indices contracted at a binary evaluation node.
///
/// These are the indices present in *both* children's (canonical) result
/// indices but absent from the node's own result indices -- i.e. the indices
/// summed over by this node's product. Empty for leaves, for sums, and for
/// products with no contracted index (e.g. a pure outer/Hadamard product).
///
/// Each such index `K` is a valid mode to evaluate the subtree rooted at
/// `node` in batches: the node computes `R = sum_K f(K)`, so
/// `R = sum_{blocks b} sum_{K in b} f(K)` -- evaluating per-block and summing
/// bounds the peak memory of `K`-carrying intermediates in the subtree. A
/// custom evaluator (see CacheManager::custom_evaluator_type) can use this to
/// implement batched evaluation.
[[nodiscard]] inline Index::index_vector contracted_indices(
    meta::eval_node auto const& node) {
  Index::index_vector result;
  if (node.leaf() || !node->is_product()) return result;
  auto const& l = node.left()->canon_indices();
  auto const& r = node.right()->canon_indices();
  auto const& c = node->canon_indices();
  auto contains = [](auto const& vec, Index const& ix) {
    return std::find(vec.begin(), vec.end(), ix) != vec.end();
  };
  for (Index const& ix : l)
    if (contains(r, ix) && !contains(c, ix)) result.push_back(ix);
  return result;
}

}  // namespace sequant

#endif  // SEQUANT_EVAL_EVAL_EXPR_HPP
