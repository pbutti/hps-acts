#include "hpsacts/algorithms/HpsEventCounterAlgorithm.h"

#include <ActsExamples/Framework/AlgorithmContext.hpp>

namespace hpsacts {

HpsEventCounterAlgorithm::HpsEventCounterAlgorithm(const Config& cfg, std::unique_ptr<const Acts::Logger> logger)
    : ActsExamples::IAlgorithm("HpsEventCounterAlgorithm", std::move(logger)), m_cfg(cfg) {}

ActsExamples::ProcessCode HpsEventCounterAlgorithm::execute(const ActsExamples::AlgorithmContext& ctx) const {
  const std::size_t n = ++m_nEvents;
  m_eventNumberSum += ctx.eventNumber;
  if (m_cfg.logEvery > 0 && ctx.eventNumber % m_cfg.logEvery == 0) {
    ACTS_INFO("event " << ctx.eventNumber << " (" << n << " counted so far)");
  }
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsEventCounterAlgorithm::finalize() {
  ACTS_INFO("counted " << m_nEvents.load() << " events, sum of event numbers " << m_eventNumberSum.load());
  if (m_cfg.expectedEvents > 0 && m_nEvents.load() != m_cfg.expectedEvents) {
    ACTS_ERROR("expected " << m_cfg.expectedEvents << " events, counted " << m_nEvents.load());
    return ActsExamples::ProcessCode::ABORT;
  }
  return ActsExamples::ProcessCode::SUCCESS;
}

}  // namespace hpsacts
