#pragma once
// Trivial ACTS Examples algorithm: counts the events it is executed for. It fixes the pattern that the HPS
// algorithms of the Python chain (HpsLcioReader, HpsMeasurementMaker, ...) follow:
//   - a nested `Config` (default-constructible, plain members: they become the Python Config fields);
//   - a constructor (const Config&, std::unique_ptr<const Acts::Logger>) and `config()`, as
//     ACTS_PYTHON_DECLARE_ALGORITHM (ActsPython/Utilities/Macros.hpp) requires;
//   - a const, thread-safe execute(): per-algorithm state is atomic (the Sequencer may run events in parallel).
#include <ActsExamples/Framework/IAlgorithm.hpp>
#include <ActsExamples/Framework/ProcessCode.hpp>

#include <Acts/Utilities/Logger.hpp>

#include <atomic>
#include <cstddef>
#include <memory>

namespace ActsExamples {
struct AlgorithmContext;
}

namespace hpsacts {

class HpsEventCounterAlgorithm final : public ActsExamples::IAlgorithm {
 public:
  struct Config {
    /// Log the event number at INFO every `logEvery` events (0: never)
    std::size_t logEvery = 0;
    /// If > 0, finalize() returns ABORT when the number of executed events differs
    std::size_t expectedEvents = 0;
  };

  HpsEventCounterAlgorithm(const Config& cfg, std::unique_ptr<const Acts::Logger> logger);

  ActsExamples::ProcessCode execute(const ActsExamples::AlgorithmContext& ctx) const override;
  ActsExamples::ProcessCode finalize() override;

  const Config& config() const { return m_cfg; }
  /// Number of events executed so far
  std::size_t nEvents() const { return m_nEvents.load(); }
  /// Sum of the event numbers seen (N events 0..N-1 give N(N-1)/2): checks that each event came once
  std::size_t eventNumberSum() const { return m_eventNumberSum.load(); }

 private:
  Config m_cfg;
  mutable std::atomic<std::size_t> m_nEvents{0};
  mutable std::atomic<std::size_t> m_eventNumberSum{0};
};

}  // namespace hpsacts
