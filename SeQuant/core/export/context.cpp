#include <SeQuant/core/export/context.hpp>
#include <SeQuant/core/irreps/any.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <algorithm>
#include <type_traits>

namespace sequant {

namespace detail {

struct ExportIrrepData {
  struct Entry {
    AnyIrrepSet irreps;
    /// Whether the IRREPs have been computed (for an intermediate or
    /// result) rather than being obtained from the IRREP context
    bool computed = false;
  };

  std::optional<AnyIrrepContext> context;
  std::map<Tensor, Entry, TensorBlockLessThanComparator> registry;
};

}  // namespace detail

ZeroStrategy operator|(ZeroStrategy lhs, ZeroStrategy rhs) {
  using underlying_type = std::underlying_type_t<ZeroStrategy>;
  return static_cast<ZeroStrategy>(static_cast<underlying_type>(lhs) |
                                   static_cast<underlying_type>(rhs));
}

ZeroStrategy operator&(ZeroStrategy lhs, ZeroStrategy rhs) {
  using underlying_type = std::underlying_type_t<ZeroStrategy>;
  return static_cast<ZeroStrategy>(static_cast<underlying_type>(lhs) &
                                   static_cast<underlying_type>(rhs));
}

bool operator!(ZeroStrategy strategy) {
  return !static_cast<std::underlying_type_t<ZeroStrategy>>(strategy);
}

StrategyPair::StrategyPair(LoadStrategy load, ZeroStrategy zero)
    : load(load), zero(zero) {}

StrategyPair::StrategyPair(LoadStrategy load) : load(load) {}

StrategyPair::StrategyPair(ZeroStrategy zero) : zero(zero) {}

UsageSet &UsageSet::operator=(Usage usage) {
  m_val = static_cast<Value>(usage);
  return *this;
}

UsageSet &UsageSet::operator|=(UsageSet usage) {
  m_val |= usage.m_val;
  return *this;
}

UsageSet &UsageSet::operator&=(UsageSet usage) {
  m_val &= usage.m_val;
  return *this;
}

UsageSet &UsageSet::operator|=(Usage usage) {
  m_val |= static_cast<Value>(usage);
  return *this;
}

UsageSet &UsageSet::operator&=(Usage usage) {
  m_val &= static_cast<Value>(usage);
  return *this;
}

bool operator&(UsageSet set, Usage usage) {
  return set.m_val & static_cast<UsageSet::Value>(usage);
}

bool operator&(Usage usage, UsageSet set) { return set & usage; }

bool operator==(UsageSet set, Usage usage) {
  return set.m_val == static_cast<UsageSet::Value>(usage);
}

bool operator==(Usage usage, UsageSet set) { return set == usage; }

bool operator!=(UsageSet set, Usage usage) { return !(set == usage); }

bool operator!=(Usage usage, UsageSet set) { return set != usage; }

ExportContext::ExportContext(TensorStrategyMap tensorMap,
                             VariableStrategyMap variableMap)
    : m_tensorStrategies({{ID_GLOBAL, std::move(tensorMap)}}),
      m_variableStrategies({{ID_GLOBAL, std::move(variableMap)}}) {}

ExportContext::ExportContext(VariableStrategyMap map)
    : m_variableStrategies({{ID_GLOBAL, std::move(map)}}) {}

ExportContext::~ExportContext() = default;

LoadStrategy ExportContext::loadStrategy(const Tensor &tensor) const {
  if (auto map_iter = m_tensorStrategies.find(ID_GLOBAL);
      map_iter != m_tensorStrategies.end()) {
    auto iter = map_iter->second.find(tensor);
    if (iter != map_iter->second.end() && iter->second.load.has_value()) {
      return *iter->second.load;
    }
  }

  if (has_current_expression_id()) {
    if (auto map_iter = m_tensorStrategies.find(current_expression_id());
        map_iter != m_tensorStrategies.end()) {
      auto iter = map_iter->second.find(tensor);
      if (iter != map_iter->second.end() && iter->second.load.has_value()) {
        return *iter->second.load;
      }
    }
  }

  return LoadStrategy::Create;
}

LoadStrategy ExportContext::loadStrategy(const Variable &variable) const {
  if (auto map_iter = m_variableStrategies.find(ID_GLOBAL);
      map_iter != m_variableStrategies.end()) {
    auto iter = map_iter->second.find(variable);
    if (iter != map_iter->second.end() && iter->second.load.has_value()) {
      return *iter->second.load;
    }
  }

  if (has_current_expression_id()) {
    if (auto map_iter = m_variableStrategies.find(current_expression_id());
        map_iter != m_variableStrategies.end()) {
      auto iter = map_iter->second.find(variable);
      if (iter != map_iter->second.end() && iter->second.load.has_value()) {
        return *iter->second.load;
      }
    }
  }

  return LoadStrategy::Create;
}

void ExportContext::setLoadStrategy(
    const Tensor &tensor, LoadStrategy strategy,
    const std::optional<std::size_t> &expression_id) {
  std::size_t id = expression_id.value_or(
      has_current_expression_id() ? current_expression_id() : ID_GLOBAL);

  auto iter = m_tensorStrategies[id].find(tensor);

  if (iter == m_tensorStrategies[id].end()) {
    m_tensorStrategies[id][tensor] = StrategyPair(strategy);
  } else {
    iter->second.load = strategy;
  }
}

void ExportContext::setLoadStrategy(
    const Variable &variable, LoadStrategy strategy,
    const std::optional<std::size_t> &expression_id) {
  std::size_t id = expression_id.value_or(
      has_current_expression_id() ? current_expression_id() : ID_GLOBAL);

  auto iter = m_variableStrategies[id].find(variable);

  if (iter == m_variableStrategies[id].end()) {
    m_variableStrategies[id][variable] = StrategyPair(strategy);
  } else {
    iter->second.load = strategy;
  }
}

ZeroStrategy ExportContext::zeroStrategy(const Tensor &tensor) const {
  if (auto map_iter = m_tensorStrategies.find(ID_GLOBAL);
      map_iter != m_tensorStrategies.end()) {
    auto iter = map_iter->second.find(tensor);
    if (iter != map_iter->second.end() && iter->second.zero.has_value()) {
      return *iter->second.zero;
    }
  }

  if (has_current_expression_id()) {
    if (auto map_iter = m_tensorStrategies.find(current_expression_id());
        map_iter != m_tensorStrategies.end()) {
      auto iter = map_iter->second.find(tensor);
      if (iter != map_iter->second.end() && iter->second.zero.has_value()) {
        return *iter->second.zero;
      }
    }
  }

  return ZeroStrategy::ZeroOnCreate;
}

ZeroStrategy ExportContext::zeroStrategy(const Variable &variable) const {
  if (auto map_iter = m_variableStrategies.find(ID_GLOBAL);
      map_iter != m_variableStrategies.end()) {
    auto iter = map_iter->second.find(variable);
    if (iter != map_iter->second.end() && iter->second.zero.has_value()) {
      return *iter->second.zero;
    }
  }

  if (has_current_expression_id()) {
    if (auto map_iter = m_variableStrategies.find(current_expression_id());
        map_iter != m_variableStrategies.end()) {
      auto iter = map_iter->second.find(variable);
      if (iter != map_iter->second.end() && iter->second.zero.has_value()) {
        return *iter->second.zero;
      }
    }
  }

  return ZeroStrategy::ZeroOnCreate;
}

void ExportContext::setZeroStrategy(
    const Tensor &tensor, ZeroStrategy strategy,
    const std::optional<std::size_t> &expression_id) {
  std::size_t id = expression_id.value_or(
      has_current_expression_id() ? current_expression_id() : ID_GLOBAL);

  auto iter = m_tensorStrategies[id].find(tensor);

  if (iter == m_tensorStrategies[id].end()) {
    m_tensorStrategies[id][tensor] = StrategyPair(strategy);
  } else {
    iter->second.zero = strategy;
  }
}

void ExportContext::setZeroStrategy(
    const Variable &variable, ZeroStrategy strategy,
    const std::optional<std::size_t> &expression_id) {
  std::size_t id = expression_id.value_or(
      has_current_expression_id() ? current_expression_id() : ID_GLOBAL);

  auto iter = m_variableStrategies[id].find(variable);

  if (iter == m_variableStrategies[id].end()) {
    m_variableStrategies[id][variable] = StrategyPair(strategy);
  } else {
    iter->second.zero = strategy;
  }
}

bool ExportContext::rewrite(Tensor &) const { return false; }

bool ExportContext::rewrite(Variable &) const { return false; }

bool ExportContext::inside_named_section() const {
  return m_currentSection.has_value();
}

const std::string &ExportContext::current_section_name() const {
  return m_currentSection.value();
}

void ExportContext::set_current_section_name(std::string name) {
  m_currentSection = std::move(name);
}

void ExportContext::clear_current_section_name() { m_currentSection.reset(); }

bool ExportContext::has_current_expression_id() const {
  return m_currentExpressionID.has_value();
}

std::size_t ExportContext::current_expression_id() const {
  return m_currentExpressionID.value();
}

void ExportContext::set_current_expression_id(std::size_t id) {
  m_currentExpressionID = id;
}

void ExportContext::clear_current_expression_id() {
  m_currentExpressionID.reset();
}

std::span<const Index> ExportContext::batch_indices(
    std::optional<std::size_t>) const {
  return {};
}

void ExportContext::set_batch_indices(std::span<const Index>,
                                      std::optional<std::size_t>) {
  throw Exception(
      "The generator this context belongs to does not support index batching");
}

std::span<const Index> ExportContext::contracted_batch_indices(
    std::optional<std::size_t>) const {
  return {};
}

void ExportContext::set_contracted_batch_indices(std::span<const Index>,
                                                 std::optional<std::size_t>) {
  throw Exception(
      "The generator this context belongs to does not support batching over "
      "contracted indices");
}

bool ExportContext::is_batched(std::optional<std::size_t> id) const {
  return !batch_indices(std::move(id)).empty();
}

bool ExportContext::is_index_batched(const Index &idx,
                                     std::optional<std::size_t> id) const {
  const auto &indices = batch_indices(std::move(id));

  return std::ranges::find(indices, idx) != indices.end();
}

void ExportContext::set_irrep_context(AnyIrrepContext ctx) {
  m_irrepData.get_or_create().context = std::move(ctx);
}

bool ExportContext::has_irrep_context() const {
  return m_irrepData.get() && m_irrepData.get()->context.has_value();
}

const AnyIrrepContext &ExportContext::irrep_context() const {
  if (!has_irrep_context()) {
    throw Exception("No IRREP context has been set");
  }

  return m_irrepData.get()->context.value();
}

const AnyIrrepSet *ExportContext::irreps_of(const Tensor &tensor) const {
  if (!m_irrepData.get()) {
    return nullptr;
  }

  const auto &registry = m_irrepData.get()->registry;
  auto it = registry.find(tensor);

  return it == registry.end() ? nullptr : &it->second.irreps;
}

const AnyIrrepSet *ExportContext::computed_irreps_of(
    const Tensor &tensor) const {
  if (!m_irrepData.get()) {
    return nullptr;
  }

  const auto &registry = m_irrepData.get()->registry;
  auto it = registry.find(tensor);

  return it == registry.end() || !it->second.computed ? nullptr
                                                      : &it->second.irreps;
}

void ExportContext::register_irreps(const Tensor &tensor, AnyIrrepSet irreps,
                                    IrrepOrigin origin) {
  auto &registry = m_irrepData.get_or_create().registry;
  const bool computed = origin != IrrepOrigin::Input;

  auto [it, inserted] = registry.try_emplace(
      tensor,
      detail::ExportIrrepData::Entry{.irreps = irreps, .computed = computed});
  if (inserted) {
    return;
  }

  detail::ExportIrrepData::Entry &entry = it->second;
  entry.computed |= computed;

  if (origin == IrrepOrigin::Result) {
    entry.irreps.unite(irreps);
  } else if (entry.irreps != irreps) {
    throw Exception("Conflicting IRREPs for tensor " +
                    toUtf8(tensor.to_latex()) + ": " +
                    entry.irreps.to_string() + " vs. " + irreps.to_string());
  }
}

namespace detail {

ExportIrrepDataHolder::ExportIrrepDataHolder() = default;

ExportIrrepDataHolder::ExportIrrepDataHolder(const ExportIrrepDataHolder &other)
    : m_data(other.m_data ? std::make_unique<ExportIrrepData>(*other.m_data)
                          : nullptr) {}

ExportIrrepDataHolder::ExportIrrepDataHolder(
    ExportIrrepDataHolder &&other) noexcept = default;

ExportIrrepDataHolder &ExportIrrepDataHolder::operator=(
    const ExportIrrepDataHolder &other) {
  if (this != &other) {
    m_data = other.m_data ? std::make_unique<ExportIrrepData>(*other.m_data)
                          : nullptr;
  }
  return *this;
}

ExportIrrepDataHolder &ExportIrrepDataHolder::operator=(
    ExportIrrepDataHolder &&other) noexcept = default;

ExportIrrepDataHolder::~ExportIrrepDataHolder() = default;

const ExportIrrepData *ExportIrrepDataHolder::get() const {
  return m_data.get();
}

ExportIrrepData &ExportIrrepDataHolder::get_or_create() {
  if (!m_data) {
    m_data = std::make_unique<ExportIrrepData>();
  }
  return *m_data;
}

}  // namespace detail

}  // namespace sequant
