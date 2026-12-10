#pragma once
// HpsLcioCheckAlgorithm: consumes the whiteboard containers HpsLcioReader writes and validates
// them: per-event consistency (cluster counts vs the truth container, cluster indices in range,
// matched particle indices in range, a non-empty AtPerigee-ish state per track) plus configurable
// totals over the whole run (events, clusters, tracks, track hits). finalize() prints a summary
// and returns ABORT on any configured mismatch: this is the automated check of the reader chain
// (sequencer plan section 1c/1d, validation items 1 and 4).
#include "hpsacts/HpsLcioEventData.h"

#include <ActsExamples/EventData/SimParticle.hpp>
#include <ActsExamples/Framework/AlgorithmContext.hpp>
#include <ActsExamples/Framework/DataHandle.hpp>
#include <ActsExamples/Framework/IAlgorithm.hpp>
#include <ActsExamples/Framework/ProcessCode.hpp>

#include <Acts/Utilities/Logger.hpp>

#include <atomic>
#include <cstddef>
#include <string>

namespace ActsExamples {
struct AlgorithmContext;
}

namespace hpsacts {

class HpsLcioCheckAlgorithm final : public ActsExamples::IAlgorithm {
 public:
  struct Config {
    /// Whiteboard keys: the same defaults as HpsLcioReader.
    std::string clusters = "hps_clusters";
    std::string javaTracks = "hps_java_tracks";
    std::string clusterTruth = "hps_cluster_truth";
    std::string particles = "particles";
    std::string eventInfo = "hps_event_info";
    /// Expected totals over the run; 0 = no check. Known values of the 4816-event muon sample:
    /// events 4816, clusters 57332, tracks 4430, trackHits 53611 (all mapped to clusters).
    std::size_t expectedEvents = 0;
    std::size_t expectedClusters = 0;
    std::size_t expectedTracks = 0;
    std::size_t expectedTrackHits = 0;
  };

  HpsLcioCheckAlgorithm(const Config& cfg, std::unique_ptr<const Acts::Logger> logger);

  ActsExamples::ProcessCode execute(const ActsExamples::AlgorithmContext& ctx) const override;
  ActsExamples::ProcessCode initialize() override;
  ActsExamples::ProcessCode finalize() override;

  const Config& config() const { return m_cfg; }

  // totals, for tests
  std::size_t nEvents() const { return m_nEvents.load(); }
  std::size_t nClusters() const { return m_nClusters.load(); }
  std::size_t nTracks() const { return m_nTracks.load(); }
  std::size_t nTrackHits() const { return m_nTrackHits.load(); }
  std::size_t nTrackHitsUnmapped() const { return m_nTrackHitsUnmapped.load(); }
  std::size_t nClustersWithTruth() const { return m_nClustersWithTruth.load(); }
  std::size_t nTracksWithParticle() const { return m_nTracksWithParticle.load(); }

 private:
  Config m_cfg;
  mutable std::atomic<std::size_t> m_nEvents{0};
  mutable std::atomic<std::size_t> m_nClusters{0};
  mutable std::atomic<std::size_t> m_nTracks{0};
  mutable std::atomic<std::size_t> m_nTrackHits{0};
  mutable std::atomic<std::size_t> m_nTrackHitsUnmapped{0};
  mutable std::atomic<std::size_t> m_nClustersWithTruth{0};
  mutable std::atomic<std::size_t> m_nTracksWithParticle{0};

  ActsExamples::ReadDataHandle<ClusterContainer> m_clusters{this, "Clusters"};
  ActsExamples::ReadDataHandle<JavaTrackContainer> m_javaTracks{this, "JavaTracks"};
  ActsExamples::ReadDataHandle<ClusterTruthContainer> m_clusterTruth{this, "ClusterTruth"};
  ActsExamples::ReadDataHandle<ActsExamples::SimParticleContainer> m_particles{this, "Particles"};
  ActsExamples::ReadDataHandle<HpsEventInfo> m_eventInfo{this, "EventInfo"};
};

}  // namespace hpsacts
