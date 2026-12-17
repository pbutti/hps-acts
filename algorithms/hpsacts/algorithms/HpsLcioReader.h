#pragma once
// HpsLcioReader: reads hps-java LCIO recon files (patched LCIO, HPS/LCIO branch hps-lcsim-compat)
// into the ACTS Examples whiteboard, as an ActsExamples::IReader for the Sequencer.
//
// Per event it writes (config keys give the whiteboard names):
//   hps_clusters        std::vector<hpsacts::StripCluster>   detector frame, cluster order
//   hps_java_tracks     std::vector<hpsacts::JavaTrack>      KalmanFullTracks + truth match
//   hps_cluster_truth   std::vector<hpsacts::ClusterTruth>   one entry per cluster
//   hps_sim_hits        std::vector<hpsacts::SimHitInfo>     TrackerHits positions, detector
//                       frame, SimTrackerHit collection order (empty if the collection is absent)
//   particles           ActsExamples::SimParticleContainer   tracking frame, MCParticle order
//   hps_event_info      hpsacts::HpsEventInfo                run / LCIO event / detector
//
// The reader does NO geometry work (no mapping to surfaces, no measurement creation):
// that is HpsMeasurementMaker's job, so re-mapping with another geometry never re-reads the file.
//
// Event access is strictly SEQUENTIAL: the constructor counts the events in one pass (LCIO's random
// access event map is unreliable on these files: 4731 vs 4816 entries, main plan section 5) and
// read() takes the next event, requiring ctx.eventNumber to match. Any other order (multithreaded
// Sequencer, skipped events without matching reads) is an error: run with 1 thread.
#include "hpsacts/HpsLcioEventData.h"

#include <ActsExamples/EventData/SimParticle.hpp>
#include <ActsExamples/Framework/AlgorithmContext.hpp>
#include <ActsExamples/Framework/DataHandle.hpp>
#include <ActsExamples/Framework/IReader.hpp>
#include <ActsExamples/Framework/ProcessCode.hpp>

#include <Acts/Utilities/Logger.hpp>

#include <IO/LCReader.h>

#include <cstddef>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace EVENT {
class LCEvent;
class LCCollection;
}  // namespace EVENT

namespace hpsacts {

class HpsLcioReader final : public ActsExamples::IReader {
 public:
  struct Config {
    /// Input slcio file (hps-java file; read with the patched LCIO).
    std::string input;
    // LCIO collection names
    std::string clusters = "StripClusterer_SiTrackerHitStrip1D";
    std::string tracks = "KalmanFullTracks";
    std::string trackToParticle = "KalmanFullTracksToMCParticleRelations";
    std::string mcParticles = "MCParticle";
    std::string simHits = "TrackerHits";
    std::string rawToSim = "SVTTrueHitRelations";
    // Whiteboard keys
    std::string clustersOut = "hps_clusters";
    std::string javaTracksOut = "hps_java_tracks";
    std::string clusterTruthOut = "hps_cluster_truth";
    std::string simHitsOut = "hps_sim_hits";
    std::string particlesOut = "particles";
    std::string eventInfoOut = "hps_event_info";
    /// Abort in initialize() if the file has a different number of events (0: no check).
    std::size_t expectedEvents = 0;
    /// Log progress every n events (0: never).
    std::size_t logEvery = 0;
    /// Abort when read() is called out of order (always true for now; the field exists so the
    /// failure message can name the config).
    bool allowOutOfOrder = false;
  };

  /// Signature fixed by ACTS_PYTHON_DECLARE_READER.
  HpsLcioReader(const Config& cfg, Acts::Logging::Level level);

  // IReader / SequenceElement
  std::pair<std::size_t, std::size_t> availableEvents() const override;
  ActsExamples::ProcessCode initialize() override;
  ActsExamples::ProcessCode read(const ActsExamples::AlgorithmContext& ctx) override;
  ActsExamples::ProcessCode skip(std::size_t events) override;
  ActsExamples::ProcessCode finalize() override;
  std::string name() const override { return "HpsLcioReader"; }
  std::string_view typeName() const override { return "HpsLcioReader"; }

  const Config& config() const { return m_cfg; }
  std::size_t nEvents() const { return m_eventNumbers.size(); }

 private:
  /// Decode one LCIO event onto the whiteboard of ctx.
  ActsExamples::ProcessCode decode(const ActsExamples::AlgorithmContext& ctx,
                                   const EVENT::LCEvent& event);
  /// The ACTS logging macros call logger().
  const Acts::Logger& logger() const { return *m_logger; }

  Config m_cfg;
  std::unique_ptr<const Acts::Logger> m_logger;
  std::unique_ptr<IO::LCReader> m_reader;
  /// (run, event) of every event, in file order, from the initialize() counting pass.
  std::vector<std::pair<std::int32_t, std::int32_t>> m_eventNumbers;
  /// Next Sequencer event number read() expects.
  std::size_t m_next = 0;
  /// Serializes read(): LCIO is a sequential single-stream format.
  std::mutex m_readMutex;

  // Write handles (the only public way onto the whiteboard); initialized with the config keys.
  ActsExamples::WriteDataHandle<ActsExamples::SimParticleContainer> m_particles{this,
                                                                                  "Particles"};
  ActsExamples::WriteDataHandle<ClusterContainer> m_clusters{this, "Clusters"};
  ActsExamples::WriteDataHandle<ClusterTruthContainer> m_clusterTruth{this, "ClusterTruth"};
  ActsExamples::WriteDataHandle<SimHitContainer> m_simHits{this, "SimHits"};
  ActsExamples::WriteDataHandle<JavaTrackContainer> m_javaTracks{this, "JavaTracks"};
  ActsExamples::WriteDataHandle<HpsEventInfo> m_eventInfo{this, "EventInfo"};
};

}  // namespace hpsacts
