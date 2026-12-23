#ifndef SEQUANT_CORE_EXPORT_BATCHCHECKER_HPP
#define SEQUANT_CORE_EXPORT_BATCHCHECKER_HPP

#include <SeQuant/core/export/forwarding_generator.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/space.hpp>

#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace sequant {

/// Tracks which slots of a tensor are sliced by batching loops.
///
/// A batching loop restricts every tensor access to the current batch of the
/// loop indices. A tensor that is persisted inside a loop therefore only holds
/// the batches of the iterations that have run so far. Loading it again in the
/// same loop is only safe if every loop index sits in the slot it had when the
/// tensor was persisted: any other arrangement selects a batch that belongs to
/// a different iteration, and the result silently depends on the loop order and
/// on how the index range is split into batches.
///
/// The loop structure mirrors the one of the ITF generator: consecutive
/// expressions whose batch indices extend those of the previous expression
/// share one loop nest.
class BatchSliceChecker {
 public:
  /// Announces the batch indices of the next expression
  void begin_expression(std::span<const Index> batch_indices);

  /// Ends all open loops (e.g. at the end of a named section)
  void end_batching();

  /// Records that the given tensor was persisted in the current loop nest
  void persist(const Tensor &tensor);

  /// @throw Exception if the tensor was persisted in the current loop nest
  /// with its loop indices in different slots
  void load(const Tensor &tensor) const;

 private:
  using Slots = std::vector<std::pair<std::size_t, Index>>;
  using Key = std::pair<std::wstring, std::vector<IndexSpace>>;

  std::vector<Index> m_loop_indices;
  std::map<Key, Slots> m_persisted;

  static Key key(const Tensor &tensor);
  Slots slots(const Tensor &tensor) const;
};

/// Wrapper for other Generators that verifies that tensors persisted inside
/// batching loops are only loaded back with their loop indices in the same
/// slots (see BatchSliceChecker). All callbacks are forwarded unchanged;
/// violations are reported by throwing an Exception.
template <typename MainGenerator, typename MainContext = MainGenerator::Context>
class BatchCheckingGenerator final
    : public ForwardingGenerator<MainGenerator, MainContext> {
 private:
  using Base = ForwardingGenerator<MainGenerator, MainContext>;

 public:
  BatchCheckingGenerator(MainGenerator generator)
      : Base(std::move(generator)) {}

  using Base::load;
  using Base::persist;

  void load(const Tensor &tensor, bool set_to_zero,
            const MainContext &ctx) override {
    m_checker.load(tensor);
    Base::load(tensor, set_to_zero, ctx);
  }

  void persist(const Tensor &tensor, const MainContext &ctx) override {
    m_checker.persist(tensor);
    Base::persist(tensor, ctx);
  }

  void begin_expression(const MainContext &ctx) override {
    if (this->supports_index_batching()) {
      m_checker.begin_expression(
          ctx.batch_indices(ctx.current_expression_id()));
    }
    Base::begin_expression(ctx);
  }

  void end_named_section(std::string_view name,
                         const MainContext &ctx) override {
    m_checker.end_batching();
    Base::end_named_section(name, ctx);
  }

 private:
  BatchSliceChecker m_checker;
};

}  // namespace sequant

#endif  // SEQUANT_CORE_EXPORT_BATCHCHECKER_HPP
