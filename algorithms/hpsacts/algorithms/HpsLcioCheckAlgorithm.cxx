#include "hpsacts/algorithms/HpsLcioCheckAlgorithm.h"

#include <ActsExamples/EventData/SimParticle.hpp>
#include <ActsExamples/Framework/WhiteBoard.hpp>

#include <format>
#include <stdexcept>

namespace hpsacts {

HpsLcioCheckAlgorithm::HpsLcioCheckAlgorithm(const Config& cfg,
                                             std::unique_ptr<const Acts::Logger> logger)
    : ActsExamples::IAlgorithm("HpsLcioCheckAlgorithm", std::move(logger)), m_cfg(cfg) {
  // Handle keys from the constructor (the stock pattern; see HpsLcioReader).
  m_clusters.initialize(m_cfg.clusters);
  m_javaTracks.initialize(m_cfg.javaTracks);
  m_clusterTruth.initialize(m_cfg.clusterTruth);
  m_particles.initialize(m_cfg.particles);
  m_eventInfo.initialize(m_cfg.eventInfo);
}

ActsExamples::ProcessCode HpsLcioCheckAlgorithm::initialize() {
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsLcioCheckAlgorithm::execute(
    const ActsExamples::AlgorithmContext& ctx) const {
  const auto& clusters = m_clusters(ctx);
  const auto& tracks = m_javaTracks(ctx);
  const auto& truth = m_clusterTruth(ctx);
  const auto& particles = m_particles(ctx);
  const auto& info = m_eventInfo(ctx);

  // container shape
  if (truth.size() != clusters.size()) {
    ACTS_ERROR("event " << ctx.eventNumber << ": " << m_cfg.clusterTruth << " has "
                        << truth.size() << " entries, " << m_cfg.clusters << " has "
                        << clusters.size());
    return ActsExamples::ProcessCode::ABORT;
  }
  if (info.runNumber == 0 && info.detectorName.empty()) {
    ACTS_ERROR("event " << ctx.eventNumber << ": empty " << m_cfg.eventInfo);
    return ActsExamples::ProcessCode::ABORT;
  }

  for (std::size_t i = 0; i < clusters.size(); ++i) {
    if (clusters[i].index != i) {
      ACTS_ERROR("event " << ctx.eventNumber << ": cluster " << i << " has index "
                          << clusters[i].index);
      return ActsExamples::ProcessCode::ABORT;
    }
    for (std::uint32_t p : truth[i].particles) {
      if (p >= particles.size()) {
        ACTS_ERROR("event " << ctx.eventNumber << ": cluster " << i << " points at particle "
                            << p << " of " << particles.size());
        return ActsExamples::ProcessCode::ABORT;
      }
    }
  }

  for (std::size_t t = 0; t < tracks.size(); ++t) {
    const JavaTrack& jt = tracks[t];
    if (jt.matchedParticle >= static_cast<int>(particles.size())) {
      ACTS_ERROR("event " << ctx.eventNumber << ": track " << t << " points at particle "
                          << jt.matchedParticle << " of " << particles.size());
      return ActsExamples::ProcessCode::ABORT;
    }
    if (jt.states.empty()) {
      ACTS_ERROR("event " << ctx.eventNumber << ": track " << t << " has no TrackState");
      return ActsExamples::ProcessCode::ABORT;
    }
    if (jt.ndf + 5 != static_cast<int>(jt.clusterIndices.size()) && jt.ndf > 0) {
      // hps-java convention: ndf = nHits - 5. Not fatal (truth tracks differ), but suspicious.
      ACTS_WARNING("event " << ctx.eventNumber << ": track " << t << " has ndf " << jt.ndf
                             << " but " << jt.clusterIndices.size() << " hits");
    }
    for (int idx : jt.clusterIndices) {
      if (idx < -1 || idx >= static_cast<int>(clusters.size())) {
        ACTS_ERROR("event " << ctx.eventNumber << ": track " << t << " hit index " << idx
                            << " outside the cluster collection of " << clusters.size());
        return ActsExamples::ProcessCode::ABORT;
      }
    }
  }

  // accumulate totals
  m_nEvents += 1;
  m_nClusters += clusters.size();
  m_nTracks += tracks.size();
  for (const auto& jt : tracks) {
    m_nTrackHits += jt.clusterIndices.size();
    m_nTrackHitsUnmapped += static_cast<std::size_t>(
        std::count(jt.clusterIndices.begin(), jt.clusterIndices.end(), -1));
    if (jt.matchedParticle >= 0) {
      m_nTracksWithParticle += 1;
    }
  }
  for (const auto& t : truth) {
    if (!t.particles.empty()) {
      m_nClustersWithTruth += 1;
    }
  }
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsLcioCheckAlgorithm::finalize() {
  ACTS_INFO("LCIO reader check: events " << m_nEvents.load() << ", clusters " << m_nClusters.load()
                                         << " (with truth " << m_nClustersWithTruth.load()
                                         << "), tracks " << m_nTracks.load() << " (with matched "
                                         << m_nTracksWithParticle.load() << "), track hits "
                                         << m_nTrackHits.load() << " (unmapped "
                                         << m_nTrackHitsUnmapped.load() << ")");
  struct Expected {
    std::size_t got;
    std::size_t want;
    const char* what;
  };
  const Expected checks[] = {
      {m_nEvents.load(), m_cfg.expectedEvents, "events"},
      {m_nClusters.load(), m_cfg.expectedClusters, "clusters"},
      {m_nTracks.load(), m_cfg.expectedTracks, "tracks"},
      {m_nTrackHits.load(), m_cfg.expectedTrackHits, "track hits"},
  };
  bool ok = true;
  for (const auto& c : checks) {
    if (c.want > 0 && c.got != c.want) {
      ACTS_ERROR("expected " << c.want << " " << c.what << ", got " << c.got);
      ok = false;
    }
  }
  if (m_nTrackHitsUnmapped.load() != 0) {
    ACTS_ERROR("every Java track hit must map to a strip cluster, "
               << m_nTrackHitsUnmapped.load() << " do not");
    ok = false;
  }
  if (!ok) {
    return ActsExamples::ProcessCode::ABORT;
  }
  ACTS_INFO("LCIO READER CHECK PASSED");
  return ActsExamples::ProcessCode::SUCCESS;
}

}  // namespace hpsacts
