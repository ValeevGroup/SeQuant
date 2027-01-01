#ifndef SEQUANT_CORE_EXPORT_GENERATIONOPTIMIZER_HPP
#define SEQUANT_CORE_EXPORT_GENERATIONOPTIMIZER_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/export/forwarding_generator.hpp>
#include <SeQuant/core/export/generator.hpp>
#include <SeQuant/core/export/utils.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/tensor.hpp>

#include <pv/polymorphic_variant.hpp>

#include <range/v3/algorithm/find.hpp>

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <optional>
#include <ranges>
#include <stack>
#include <utility>
#include <variant>

namespace sequant {

/// Wrapper for other Generators that will perform optimizations on received
/// actions before passing them along to the wrapped generator for actual code
/// generation.
template <typename MainGenerator, typename MainContext = MainGenerator::Context>
class GenerationOptimizer final
    : public ForwardingGenerator<MainGenerator, MainContext> {
 private:
  using Base = ForwardingGenerator<MainGenerator, MainContext>;
  using Base::m_generator;

  using Object = std::variant<Tensor, Variable>;

  enum class OperationType : std::uint8_t {
    Create,
    Load,
    LoadAndZero,
    Zero,
    Unload,
    Destroy,
    Persist,
    Compute,
  };

  enum class MemoryAction : std::uint8_t {
    Deallocate,
    None,
    Allocate,
  };

  class AbstractOperation {
   public:
    AbstractOperation(Object obj) : m_object(std::move(obj)) {}

    void execute(MainGenerator &generator, const MainContext &ctx) {
      std::visit([&](const auto &obj) { execute(obj, generator, ctx); },
                 m_object);
    }

    virtual void execute(const Tensor &tensor, MainGenerator &generator,
                         const MainContext &ctx) = 0;
    virtual void execute(const Variable &variable, MainGenerator &generator,
                         const MainContext &ctx) = 0;

    virtual OperationType type() const = 0;

    const Object &object() const { return m_object; }

    /// @returns The expression computed by this operation (if it is a
    /// Compute that has one)
    virtual const ExprPtr *expression() const { return nullptr; }

    /// @returns Whether this operation cancels the provided operation. That is,
    /// executing them both in sequence will result in a no-op
    bool cancels(const AbstractOperation &other,
                 const IndexSpecificTensorBlockEqualComparator &cmp) const {
      if ((type() == OperationType::Load &&
           other.type() == OperationType::Unload) ||
          (type() == OperationType::Unload &&
           other.type() == OperationType::Load)) {
        return object_equals(other.m_object, cmp);
      }

      return false;
    }

    /// @returns Whether this operation forms a semantic pair with the provided
    /// one
    bool pairs_with(const AbstractOperation &operation,
                    const IndexSpecificTensorBlockEqualComparator &cmp) const {
      if (!object_equals(operation.m_object, cmp)) {
        return false;
      }

      const OperationType other = operation.type();

      switch (type()) {
        case OperationType::Create:
        case OperationType::Load:
        case OperationType::LoadAndZero:
          return other == OperationType::Destroy ||
                 other == OperationType::Persist ||
                 other == OperationType::Unload;
        case OperationType::Unload:
        case OperationType::Destroy:
        case OperationType::Persist:
          return other == OperationType::Create ||
                 other == OperationType::Load ||
                 other == OperationType::LoadAndZero;
        case OperationType::Zero:
        case OperationType::Compute:
          return false;
      }

      SEQUANT_UNREACHABLE;
    }

    MemoryAction memory_action() const {
      switch (type()) {
        case OperationType::Create:
        case OperationType::Load:
        case OperationType::LoadAndZero:
          return MemoryAction::Allocate;
        case OperationType::Unload:
        case OperationType::Destroy:
        case OperationType::Persist:
          return MemoryAction::Deallocate;
        case OperationType::Zero:
        case OperationType::Compute:
          return MemoryAction::None;
      }

      SEQUANT_UNREACHABLE;
    }

    std::string to_string() const {
      std::string str;
      switch (type()) {
        case OperationType::Create:
          str += "Create";
          break;
        case OperationType::Load:
          str += "Load";
          break;
        case OperationType::LoadAndZero:
          str += "Load&Zero";
          break;
        case OperationType::Zero:
          str += "Zero";
          break;
        case OperationType::Unload:
          str += "Unload";
          break;
        case OperationType::Destroy:
          str += "Destroy";
          break;
        case OperationType::Persist:
          str += "Persist";
          break;
        case OperationType::Compute:
          str += "Compute";
          break;
      }

      SEQUANT_ASSERT(!str.empty());

      str += " ";

      if (std::holds_alternative<Tensor>(m_object)) {
        str += detail::describe(std::get<Tensor>(m_object));
      } else {
        str += detail::describe(std::get<Variable>(m_object));
      }

      return str;
    }

    bool equals(const AbstractOperation &other,
                const IndexSpecificTensorBlockEqualComparator &cmp) const {
      return type() == other.type() && same_object(other, cmp);
    }

    /// @returns Whether both operations are about the same tensor or variable
    bool same_object(const AbstractOperation &other,
                     const IndexSpecificTensorBlockEqualComparator &cmp) const {
      return object_equals(other.m_object, cmp);
    }

   private:
    Object m_object;

    bool object_equals(
        const Object &other,
        const IndexSpecificTensorBlockEqualComparator &cmp) const {
      if (m_object.index() != other.index()) {
        return false;
      }

      if (std::holds_alternative<Tensor>(m_object)) {
        const Tensor &lhs = std::get<Tensor>(m_object);
        const Tensor &rhs = std::get<Tensor>(other);

        return cmp(lhs, rhs);
      }

      return std::get<Variable>(m_object) == std::get<Variable>(other);
    }
  };

  class CreateOperation final : public AbstractOperation {
   public:
    CreateOperation(Object obj, bool zero_init)
        : AbstractOperation(std::move(obj)), m_zero_init(zero_init) {}

    void execute(const Tensor &tensor, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.create(tensor, m_zero_init, ctx);
    }

    void execute(const Variable &variable, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.create(variable, m_zero_init, ctx);
    }

    OperationType type() const override { return OperationType::Create; }

   private:
    bool m_zero_init;
  };

  class LoadOperation final : public AbstractOperation {
   public:
    LoadOperation(Object obj) : AbstractOperation(std::move(obj)) {}

    void execute(const Tensor &tensor, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.load(tensor, false, ctx);
    }

    void execute(const Variable &variable, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.load(variable, false, ctx);
    }

    OperationType type() const override { return OperationType::Load; }
  };

  class LoadAndZeroOperation final : public AbstractOperation {
   public:
    LoadAndZeroOperation(Object obj) : AbstractOperation(std::move(obj)) {}

    void execute(const Tensor &tensor, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.load(tensor, true, ctx);
    }

    void execute(const Variable &variable, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.load(variable, true, ctx);
    }

    OperationType type() const override { return OperationType::LoadAndZero; }
  };

  class ZeroOperation final : public AbstractOperation {
   public:
    ZeroOperation(Object obj) : AbstractOperation(std::move(obj)) {}

    void execute(const Tensor &tensor, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.set_to_zero(tensor, ctx);
    }

    void execute(const Variable &variable, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.set_to_zero(variable, ctx);
    }

    OperationType type() const override { return OperationType::Zero; }
  };

  class UnloadOperation final : public AbstractOperation {
   public:
    UnloadOperation(Object obj) : AbstractOperation(std::move(obj)) {}

    void execute(const Tensor &tensor, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.unload(tensor, ctx);
    }

    void execute(const Variable &variable, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.unload(variable, ctx);
    }

    OperationType type() const override { return OperationType::Unload; }
  };

  class DestroyOperation final : public AbstractOperation {
   public:
    DestroyOperation(Object obj) : AbstractOperation(std::move(obj)) {}

    void execute(const Tensor &tensor, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.destroy(tensor, ctx);
    }

    void execute(const Variable &variable, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.destroy(variable, ctx);
    }

    OperationType type() const override { return OperationType::Destroy; }
  };

  class PersistOperation final : public AbstractOperation {
   public:
    PersistOperation(Object obj) : AbstractOperation(std::move(obj)) {}

    void execute(const Tensor &tensor, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.persist(tensor, ctx);
    }

    void execute(const Variable &variable, MainGenerator &generator,
                 const MainContext &ctx) override {
      generator.persist(variable, ctx);
    }

    OperationType type() const override { return OperationType::Persist; }
  };

  class ComputeOperation final : public AbstractOperation {
   public:
    ComputeOperation(Object result, ExprPtr expr)
        : AbstractOperation(std::move(result)), m_expr(std::move(expr)) {}

    void execute(const Tensor &result, MainGenerator &generator,
                 const MainContext &ctx) override {
      SEQUANT_ASSERT(m_expr);
      generator.compute(*m_expr, result, ctx);
    }

    void execute(const Variable &result, MainGenerator &generator,
                 const MainContext &ctx) override {
      SEQUANT_ASSERT(m_expr);
      generator.compute(*m_expr, result, ctx);
    }

    OperationType type() const override { return OperationType::Compute; }

    const ExprPtr *expression() const override { return &m_expr; }

   private:
    ExprPtr m_expr;
  };

  /// A Compute whose expression is broadcast over the result's modes it lacks
  class BroadcastAddOperation final : public AbstractOperation {
   public:
    BroadcastAddOperation(Tensor result, ExprPtr operand)
        : AbstractOperation(std::move(result)), m_operand(std::move(operand)) {}

    void execute(const Tensor &result, MainGenerator &generator,
                 const MainContext &ctx) override {
      SEQUANT_ASSERT(m_operand);
      generator.broadcast_add(*m_operand, result, ctx);
    }

    void execute(const Variable &, MainGenerator &,
                 const MainContext &) override {
      SEQUANT_UNREACHABLE;
    }

    OperationType type() const override { return OperationType::Compute; }

   private:
    ExprPtr m_operand;
  };

  using Operation = pv::polymorphic_variant<
      AbstractOperation, CreateOperation, LoadOperation, LoadAndZeroOperation,
      ZeroOperation, UnloadOperation, DestroyOperation, PersistOperation,
      ComputeOperation, BroadcastAddOperation>;

 public:
  GenerationOptimizer(MainGenerator generator) : Base(std::move(generator)) {}

  std::string get_format_name() const override {
    return m_generator.get_format_name() + " (optimized)";
  }

  void create(const Tensor &tensor, bool zero_init,
              const MainContext &) override {
    m_queue.emplace_back(CreateOperation(tensor, zero_init));
  }

  void load(const Tensor &tensor, bool set_to_zero,
            const MainContext &) override {
    if (set_to_zero) {
      m_queue.emplace_back(LoadAndZeroOperation(tensor));
    } else {
      m_queue.emplace_back(LoadOperation(tensor));
    }
  }

  void set_to_zero(const Tensor &tensor, const MainContext &) override {
    m_queue.emplace_back(ZeroOperation(tensor));
  }

  void unload(const Tensor &tensor, const MainContext &) override {
    m_queue.emplace_back(UnloadOperation(tensor));
  }

  void destroy(const Tensor &tensor, const MainContext &) override {
    m_queue.emplace_back(DestroyOperation(tensor));
  }

  void persist(const Tensor &tensor, const MainContext &) override {
    m_queue.emplace_back(PersistOperation(tensor));
  }

  void create(const Variable &variable, bool zero_init,
              const MainContext &) override {
    m_queue.emplace_back(CreateOperation(variable, zero_init));
  }

  void load(const Variable &variable, bool set_to_zero,
            const MainContext &) override {
    if (set_to_zero) {
      m_queue.emplace_back(LoadAndZeroOperation(variable));
    } else {
      m_queue.emplace_back(LoadOperation(variable));
    }
  }

  void set_to_zero(const Variable &variable, const MainContext &) override {
    m_queue.emplace_back(ZeroOperation(variable));
  }

  void unload(const Variable &variable, const MainContext &) override {
    m_queue.emplace_back(UnloadOperation(variable));
  }

  void destroy(const Variable &variable, const MainContext &) override {
    m_queue.emplace_back(DestroyOperation(variable));
  }

  void persist(const Variable &variable, const MainContext &) override {
    m_queue.emplace_back(PersistOperation(variable));
  }

  void compute(const Expr &expression, const Tensor &result,
               const MainContext &ctx) override {
    m_queue.emplace_back(ComputeOperation(result, expression.clone()));
    finish_block(ctx);
  }

  void compute(const Expr &expression, const Variable &result,
               const MainContext &ctx) override {
    m_queue.emplace_back(ComputeOperation(result, expression.clone()));
    finish_block(ctx);
  }

  void broadcast_add(const Expr &operand, const Tensor &result,
                     const MainContext &ctx) override {
    m_queue.emplace_back(BroadcastAddOperation(result, operand.clone()));
    finish_block(ctx);
  }

  void end_expression(const MainContext &ctx) override {
    // Assumption: Context is the same as for all queued operations
    if (inline_sums_enabled(ctx)) {
      std::move(m_queue.begin(), m_queue.end(), std::back_inserter(m_raw));
      m_queue.clear();
      inline_operands(m_raw, ctx);
      inline_additions(m_raw, ctx);
      for (Operation &op : m_raw) {
        const bool is_compute = op->type() == OperationType::Compute;
        m_queue.push_back(std::move(op));
        if (is_compute) {
          process_operation_queue(ctx);
        }
      }
      m_raw.clear();
    }
    process_operation_queue(ctx);
    process_operation_cache(ctx);

    SEQUANT_ASSERT(m_queue.empty());
    SEQUANT_ASSERT(m_cache.empty());
    SEQUANT_ASSERT(m_paired.empty());

    m_generator.end_expression(ctx);
  }

  void end_export(const MainContext &ctx) override {
    SEQUANT_ASSERT(m_queue.empty());
    SEQUANT_ASSERT(m_cache.empty());
    SEQUANT_ASSERT(m_paired.empty());

    m_generator.end_export(ctx);
  }

  void begin_expression(const MainContext &ctx) override {
    auto batch_indices = ctx.batch_indices(ctx.current_expression_id());
    std::vector<Index> cmp_indices(batch_indices.begin(), batch_indices.end());
    // Slices of a tensor that differ in a contracted batch index must not be
    // treated as the same object either
    auto contracted = ctx.contracted_batch_indices(ctx.current_expression_id());
    cmp_indices.insert(cmp_indices.end(), contracted.begin(), contracted.end());
    m_cmp.set_indices(std::move(cmp_indices));

    m_generator.begin_expression(ctx);
  }

 private:
  container::svector<Operation> m_queue;
  /// All operations of the current expression (only used when inlining sums,
  /// as that needs to look ahead)
  container::svector<Operation> m_raw;
  container::svector<Operation> m_cache;
  container::svector<std::pair<std::size_t, std::size_t>> m_paired;
  IndexSpecificTensorBlockEqualComparator m_cmp;

  /// @returns The sums that are written out in parentheses
  InlineSums inline_sums_kind(const MainContext &ctx) const {
    return std::min(m_generator.supported_inline_sums(ctx), ctx.inline_sums());
  }

  bool inline_sums_enabled(const MainContext &ctx) const {
    return inline_sums_kind(ctx) != InlineSums::None;
  }

  /// Called after an operation that finishes a block of operations (a
  /// computation)
  void finish_block(const MainContext &ctx) {
    if (inline_sums_enabled(ctx)) {
      // The operations are processed once the entire expression is known
      std::move(m_queue.begin(), m_queue.end(), std::back_inserter(m_raw));
      m_queue.clear();
      return;
    }
    process_operation_queue(ctx);
  }

  /// A summand of a sum that is to be written in parentheses
  struct Term {
    ExprPtr tensor;
    Product::scalar_type scalar{1};
  };

  /// @returns The given expression as a (scaled) tensor, if it is one
  static std::optional<Term> as_term(const ExprPtr &expr) {
    if (expr->is<Tensor>()) {
      return Term{expr};
    }
    if (expr->is<Product>() && expr->as<Product>().size() == 1 &&
        expr->as<Product>().factor(0)->is<Tensor>()) {
      return Term{expr->as<Product>().factor(0), expr->as<Product>().scalar()};
    }
    return std::nullopt;
  }

  /// @returns Whether the sum of the given terms may be written out
  bool may_inline(const container::svector<Term> &terms,
                  const MainContext &ctx) const {
    if (terms.size() < 2 || terms.size() > ctx.max_inline_sum_terms()) {
      return false;
    }
    if (inline_sums_kind(ctx) == InlineSums::Tensors) {
      return true;
    }
    const auto indices = [](const Tensor &tensor) {
      container::svector<Index> result;
      for (const Index &idx : tensor.const_indices()) result.push_back(idx);
      std::ranges::sort(result, Index::FullLabelCompare{});
      return result;
    };
    const Tensor &first = terms.front().tensor->template as<Tensor>();
    return std::ranges::all_of(terms, [&](const Term &term) {
      const Tensor &tensor = term.tensor->template as<Tensor>();
      return TensorBlockEqualComparator{}(tensor, first) &&
             indices(tensor) == indices(first);
    });
  }

  /// Takes the largest factor out of real prefactors that leaves them integers
  /// and the first one positive, e.g. 4 a - 2 b = 2 (2 a - b)
  static Product::scalar_type take_common_factor(
      container::svector<Term> &terms) {
    using boost::multiprecision::cpp_int;
    if (!std::ranges::all_of(terms, [](const Term &term) {
          return term.scalar.imag() == 0 && term.scalar.real() != 0;
        })) {
      return Product::scalar_type(1);
    }
    cpp_int numerators = 0;
    cpp_int denominators = 1;
    for (const Term &term : terms) {
      numerators = boost::multiprecision::gcd(
          numerators, boost::multiprecision::numerator(term.scalar.real()));
      denominators = boost::multiprecision::lcm(
          denominators, boost::multiprecision::denominator(term.scalar.real()));
    }
    rational factor(numerators, denominators);
    if (terms.front().scalar.real() < 0) factor = -factor;
    for (Term &term : terms) {
      term.scalar = Product::scalar_type(term.scalar.real() / factor);
    }
    return Product::scalar_type(factor);
  }

  static ExprPtr make_sum(const container::svector<Term> &terms) {
    container::svector<ExprPtr> summands;
    for (const Term &term : terms) {
      summands.push_back(term.scalar == Product::scalar_type(1)
                             ? term.tensor
                             : ex<Product>(term.scalar,
                                           ExprPtrList{term.tensor},
                                           Product::Flatten::No));
    }
    return ex<Sum>(summands.begin(), summands.end());
  }

  /// Replaces the operations [begin, end), which load and unload tensors and
  /// compute what @p compute computes at once: everything is loaded (once),
  /// then computed, then unloaded in the reverse order.
  /// @returns Where the replacement ends, or nothing (and @p ops untouched)
  /// if the loads and unloads in the range don't match up
  std::optional<std::size_t> regroup(container::svector<Operation> &ops,
                                     std::size_t begin, std::size_t end,
                                     Operation compute) const {
    struct Loaded {
      std::size_t load;
      std::optional<std::size_t> unload;
    };
    container::svector<Loaded> loaded;
    for (std::size_t i = begin; i < end; ++i) {
      const OperationType type = ops[i]->type();
      if (type == OperationType::Compute) continue;
      auto it = std::ranges::find_if(loaded, [&](const Loaded &entry) {
        return ops[entry.load]->same_object(*ops[i].operator->(), m_cmp);
      });
      if (type == OperationType::Load) {
        if (it == loaded.end()) loaded.push_back({i, std::nullopt});
      } else {
        SEQUANT_ASSERT(type == OperationType::Unload);
        if (it == loaded.end()) return std::nullopt;
        if (!it->unload) it->unload = i;
      }
    }
    if (std::ranges::any_of(
            loaded, [](const Loaded &entry) { return !entry.unload; })) {
      return std::nullopt;
    }

    container::svector<Operation> result;
    for (const Loaded &entry : loaded) {
      result.push_back(std::move(ops[entry.load]));
    }
    result.push_back(std::move(compute));
    for (const Loaded &entry : loaded | std::views::reverse) {
      result.push_back(std::move(ops[*entry.unload]));
    }

    ops.erase(ops.begin() + begin, ops.begin() + end);
    ops.insert(ops.begin() + begin, std::make_move_iterator(result.begin()),
               std::make_move_iterator(result.end()));
    return begin + result.size();
  }

  /// Replaces intermediates that are only the sum of (scaled) tensors and that
  /// are used by a single contraction by the sum as an operand of that
  /// contraction. That is,
  ///   create I; (load X; I += c X; unload X)+; R += I Y; destroy I
  /// becomes
  ///   (load X)+; R += (c1 X1 + c2 X2 + ...) Y; (unload X)+
  void inline_operands(container::svector<Operation> &ops,
                       const MainContext &ctx) const {
    // backwards, so that intermediates nested within others come first
    for (std::size_t c = ops.size(); c-- > 0;) {
      if ((ops[c]->type() != OperationType::Create &&
           ops[c]->type() != OperationType::LoadAndZero) ||
          !std::holds_alternative<Tensor>(ops[c]->object())) {
        continue;
      }
      const Tensor temp = std::get<Tensor>(ops[c]->object());

      std::size_t d = c + 1;
      while (d < ops.size() && !((ops[d]->type() == OperationType::Destroy ||
                                  ops[d]->type() == OperationType::Unload) &&
                                 ops[d]->pairs_with(ops[c], m_cmp))) {
        ++d;
      }
      if (d == ops.size()) {
        continue;
      }

      // Classify the operations in between
      container::svector<Term> terms;
      std::optional<std::size_t> contraction;
      bool valid = true;
      for (std::size_t j = c + 1; j < d && valid; ++j) {
        const OperationType type = ops[j]->type();
        if (type == OperationType::Load || type == OperationType::Unload) {
          valid = !ops[j]->pairs_with(ops[c], m_cmp);
          continue;
        }
        const ExprPtr *expr = ops[j]->expression();
        if (type != OperationType::Compute || !expr ||
            !std::holds_alternative<Tensor>(ops[j]->object())) {
          valid = false;
        } else if (std::get<Tensor>(ops[j]->object()) == temp) {
          std::optional<Term> term = as_term(*expr);
          valid = !contraction && term;
          if (valid) terms.push_back(std::move(*term));
        } else {
          // The contraction: has to use the temporary exactly once
          std::size_t uses = 0;
          if ((*expr)->is<Product>()) {
            for (const ExprPtr &factor : (*expr)->as<Product>().factors()) {
              uses += factor->is<Tensor>() && factor->as<Tensor>() == temp;
            }
          }
          valid = !contraction && uses == 1;
          contraction = j;
        }
      }
      if (!valid || !contraction || !may_inline(terms, ctx)) {
        continue;
      }

      // Build the contraction with the sum as operand
      const Product &old_product =
          (*ops[*contraction]->expression())->template as<Product>();
      const Product::scalar_type scalar =
          old_product.scalar() * take_common_factor(terms);
      const ExprPtr sum = make_sum(terms);
      container::svector<ExprPtr> factors;
      for (const ExprPtr &factor : old_product.factors()) {
        factors.push_back(factor->is<Tensor>() && factor->as<Tensor>() == temp
                              ? sum
                              : factor);
      }
      Operation inlined(
          ComputeOperation(ops[*contraction]->object(),
                           ex<Product>(scalar, factors.begin(), factors.end(),
                                       Product::Flatten::No)));

      if (std::optional<std::size_t> end =
              regroup(ops, c + 1, d, std::move(inlined))) {
        // the temporary itself is not needed anymore
        ops.erase(ops.begin() + *end);
        ops.erase(ops.begin() + c);
      }
    }
  }

  /// Replaces consecutive additions of (scaled) tensors to one tensor by the
  /// addition of their sum
  void inline_additions(container::svector<Operation> &ops,
                        const MainContext &ctx) const {
    const auto addition = [&](std::size_t i) -> std::optional<Term> {
      const ExprPtr *expr = ops[i]->expression();
      if (!expr || !std::holds_alternative<Tensor>(ops[i]->object())) {
        return std::nullopt;
      }
      std::optional<Term> term = as_term(*expr);
      // the sum must not read what it is added to
      if (term && term->tensor->template as<Tensor>().label() ==
                      std::get<Tensor>(ops[i]->object()).label()) {
        return std::nullopt;
      }
      return term;
    };

    for (std::size_t first = 0; first < ops.size(); ++first) {
      std::optional<Term> term = addition(first);
      if (!term) continue;
      const Object target = ops[first]->object();
      const auto touches_target = [&](std::size_t i) {
        return ops[i]->object() == target;
      };

      container::svector<Term> terms{std::move(*term)};
      std::size_t last = first;
      for (std::size_t i = first + 1; i < ops.size(); ++i) {
        const OperationType type = ops[i]->type();
        if (type == OperationType::Load || type == OperationType::Unload) {
          if (touches_target(i)) break;
          continue;
        }
        std::optional<Term> next = addition(i);
        if (!next || !touches_target(i)) break;
        terms.push_back(std::move(*next));
        last = i;
      }
      if (!may_inline(terms, ctx)) continue;

      // include the loads of the first term and the unloads of the last one
      std::size_t begin = first;
      while (begin > 0 && ops[begin - 1]->type() == OperationType::Load &&
             !touches_target(begin - 1)) {
        --begin;
      }
      const auto loaded_within = [&](std::size_t unload) {
        for (std::size_t i = begin; i < unload; ++i) {
          if (ops[i]->type() == OperationType::Load &&
              ops[i]->same_object(*ops[unload].operator->(), m_cmp)) {
            return true;
          }
        }
        return false;
      };
      std::size_t end = last + 1;
      while (end < ops.size() && ops[end]->type() == OperationType::Unload &&
             loaded_within(end)) {
        ++end;
      }

      const Product::scalar_type scalar = take_common_factor(terms);
      ExprPtr sum = make_sum(terms);
      if (scalar != Product::scalar_type(1)) {
        sum = ex<Product>(scalar, ExprPtrList{sum}, Product::Flatten::No);
      }
      if (std::optional<std::size_t> after =
              regroup(ops, begin, end,
                      Operation(ComputeOperation(target, std::move(sum))))) {
        first = *after - 1;
      }
    }
  }

  template <typename Iterator>
  static Iterator find_unpaired_allocation(
      Iterator begin, const Iterator end,
      const IndexSpecificTensorBlockEqualComparator &cmp) {
    if (begin == end) {
      return begin;
    }

    std::stack<Operation> deallocations;

    while (begin != end) {
      switch ((*begin)->memory_action()) {
        case MemoryAction::Deallocate:
          deallocations.push(*begin);
          break;
        case MemoryAction::None:
          break;
        case MemoryAction::Allocate: {
          const Operation &op = *begin;
          if (!deallocations.empty() &&
              op->pairs_with(deallocations.top(), cmp)) {
            deallocations.pop();
          } else {
            return begin;
          }
          break;
        }
      }

      ++begin;
    }

    return end;
  }

  void process_operation_queue(const MainContext &) {
    if (m_queue.empty()) {
      return;
    }
    // If two subsequent elements cancel each other, they can be erased without
    // having to worry about potentially violating the stack-like ordering of
    // memory operations (it will be preserved).
    for (std::size_t i = 0; i < m_queue.size() - 1; ++i) {
      if (m_queue[i]->cancels(m_queue.at(i + 1), m_cmp)) {
        m_queue.erase(m_queue.begin() + i + 1);
        m_queue.erase(m_queue.begin() + i);
        // Re-visit the previous value of i in the next iteration
        // (keep in mind that i gets incremented at the end of the loop)
        static_assert(static_cast<decltype(i)>(-1) + 1 == 0);
        i = std::max(i - 2, static_cast<decltype(i)>(-1));
      }
    }

    // If, within the given block, we have two operations that cancel each other
    // but which do not appear in subsequent order, we **might** be able to
    // remove them both. However, this will affect mess up the stack-like
    // ordering of memory operations in case that the cancelled operations are
    // themselves memory operations. Hence, some care needs to be employed when
    // attempting this. At this point, we don't have enough context information
    // available to make this choice as this will require a bidirectional flow
    // of information through the operation chain. This is because we are
    // attempting to remove a pair of operations. See also:
    // Saabas & Uustalu, Electron. Notes Theor. Comput. Sci., 190 (2007)
    // DOI: 10.1016/j.entcs.2007.02.063
    for (std::size_t i = 0; i < m_queue.size() - 1; ++i) {
      const Operation &first = m_queue.at(i);

      for (std::size_t k = i + 1; k < m_queue.size(); ++k) {
        const Operation &second = m_queue.at(k);

        if (first->pairs_with(second, m_cmp)) {
          auto pair = std::make_pair(i + m_cache.size(), k + m_cache.size());
          SEQUANT_ASSERT(
              std::ranges::find(m_paired, pair.first,
                                &decltype(m_paired)::value_type::first) ==
              m_paired.end());
          auto it = std::ranges::find(m_paired, pair.second,
                                      &decltype(m_paired)::value_type::second);
          if (it != m_paired.end()) {
            std::cout << "Clashed operation pairing: " << first->to_string()
                      << " with " << second->to_string() << std::endl;
            std::cout << "Clashed operation pairing: "
                      << m_cache.at(it->first)->to_string() << " with "
                      << m_cache.at(it->second)->to_string() << std::endl;
          }
          SEQUANT_ASSERT(
              std::ranges::find(m_paired, pair.second,
                                &decltype(m_paired)::value_type::second) ==
              m_paired.end());

          m_paired.push_back(std::move(pair));
          break;
        }
      }
    }

    m_cache.insert(m_cache.end(), std::make_move_iterator(m_queue.begin()),
                   std::make_move_iterator(m_queue.end()));
    m_queue.clear();
  }

  void optimize_operation_cache(const MainContext &) {
    // Original (i.e. pre-erasure) positions of all erased operations (sorted)
    container::svector<std::size_t> erased;

    // Translates an original position into its current one
    auto current_position = [&erased](std::size_t pos) {
      auto it = std::ranges::lower_bound(erased, pos);
      SEQUANT_ASSERT(it == erased.end() || *it != pos);
      return pos - static_cast<std::size_t>(it - erased.begin());
    };

    // Process paired operations that **might** be removed, provided we can (and
    // want to) reorder other operations to retain a consistent stack.
    // A rigorous optimization would likely require methods as those described
    // in the following publication:
    // Saabas & Uustalu, Electron. Notes Theor. Comput. Sci., 190 (2007)
    // DOI: 10.1016/j.entcs.2007.02.063
    // In particular, this would almost certainly require explicit tracking of
    // the memory stack during the individual operations.
    for (const auto &[first_pos, second_pos] : m_paired) {
      // Account for previously erased operations. Note that pairs may cross
      // (a < b < c < d for the pairs (a, c) and (b, d)) such that an erased
      // pair can have one endpoint before and one endpoint after a later pair's
      // endpoint.
      const std::size_t first_idx = current_position(first_pos);
      const std::size_t second_idx = current_position(second_pos);

      SEQUANT_ASSERT(first_idx < m_cache.size());
      SEQUANT_ASSERT(second_idx < m_cache.size());
      SEQUANT_ASSERT(first_idx < second_idx);

      const Operation &first = m_cache.at(first_idx);
      const Operation &second = m_cache.at(second_idx);
      SEQUANT_ASSERT(first->pairs_with(second, m_cmp));

      // only reloading restores what has been unloaded: a Create or LoadAndZero
      // starts from zero, and what is persisted has to stay so
      if (first->type() != OperationType::Unload ||
          second->type() != OperationType::Load) {
        continue;
      }

      if (second_idx - first_idx > 2) {
        // There is more than one intermittent operation between the pair. We
        // skip these cases for now as the required reordering seems too
        // complicated for the time being.
        continue;
      }

      const Operation &intermittent = m_cache.at(first_idx + 1);
      const MemoryAction intermittent_action = intermittent->memory_action();
      if (intermittent_action == MemoryAction::None) {
        // This case requires some more thought -> skip for now
        continue;
      }

      if (intermittent_action == MemoryAction::Allocate) {
        // Should work similar to Deallocate but hasn't been implemented yet
        continue;
      }

      SEQUANT_ASSERT(intermittent_action == MemoryAction::Deallocate);
      // If this was an allocation, the stack model would already be violated
      SEQUANT_ASSERT(first->memory_action() == MemoryAction::Deallocate);

      auto alloc_it = find_unpaired_allocation(
          m_cache.rbegin() + m_cache.size() - 1 - first_idx + 1, m_cache.rend(),
          m_cmp);
      SEQUANT_ASSERT(alloc_it != m_cache.rend());
      SEQUANT_ASSERT(std::distance(alloc_it, m_cache.rend()) > 0);
      std::size_t first_alloc_idx = std::distance(alloc_it, m_cache.rend()) - 1;
      SEQUANT_ASSERT(m_cache.at(first_alloc_idx)->pairs_with(first, m_cmp));

      alloc_it = find_unpaired_allocation(alloc_it + 1, m_cache.rend(), m_cmp);
      SEQUANT_ASSERT(alloc_it != m_cache.rend());
      SEQUANT_ASSERT(std::distance(alloc_it, m_cache.rend()) > 0);
      std::size_t intermittent_alloc_idx =
          std::distance(alloc_it, m_cache.rend()) - 1;
      SEQUANT_ASSERT(
          m_cache.at(intermittent_alloc_idx)->pairs_with(intermittent, m_cmp));

      SEQUANT_ASSERT(intermittent_alloc_idx < first_alloc_idx);
      if (first_alloc_idx - intermittent_alloc_idx == 1) {
        // The allocations happen in subsequently -> we can simply swap them
        std::swap(m_cache.at(intermittent_alloc_idx),
                  m_cache.at(first_alloc_idx));
        m_cache.erase(m_cache.begin() + second_idx);
        m_cache.erase(m_cache.begin() + first_idx);
        erased.insert(std::ranges::lower_bound(erased, first_pos), first_pos);
        erased.insert(std::ranges::lower_bound(erased, second_pos), second_pos);
        continue;
      }

      // At this point we could do a more sophisticated analysis of whether or
      // not to reorder operations in such a way that would allow for the
      // current pair of operations to be erased. However, this would require
      // sophisticated analysis including a cost function to decide whether or
      // not to move an allocation before a computation that doesn't need the
      // allocated tensor. So there is a tradeoff between increased memory usage
      // of the generated code and reduced I/O redundancies.
    }
  }

  void process_operation_cache(const MainContext &ctx) {
    SEQUANT_ASSERT(m_queue.empty());
    SEQUANT_ASSERT(m_cache.empty() ||
                   m_cache.front()->pairs_with(m_cache.back(), m_cmp));

    optimize_operation_cache(ctx);

    for (Operation &op : m_cache) {
      op->execute(m_generator, ctx);
    }

    m_cache.clear();
    m_paired.clear();
  }
};

}  // namespace sequant

#endif  // SEQUANT_CORE_EXPORT_GENERATIONOPTIMIZER_HPP
