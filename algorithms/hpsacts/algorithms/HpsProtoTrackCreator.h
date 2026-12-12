#pragma once
// HpsProtoTrackCreator: the proto-track + initial-parameter step of the HPS refit chain (sequencer
// plan section 3b, Component 4). Proto-track creation is SEPARATED from the refit: this algorithm
// writes the standard ACTS Examples types, and the stock TrackFittingAlgorithm consumes them
// untouched, so the same refit chain will serve the `java` source and the later CKF output.
//
// Per event it writes (config keys give the whiteboard names):
//   hps_proto_tracks        ActsExamples::ProtoTrackContainer    measurement indices, one per
//                           proto track, sorted along the beam coordinate
//   hps_initial_parameters  ActsExamples::TrackParametersContainer  one BoundTrackParameters per
//                           proto track (TrackFittingAlgorithm errors out if the counts differ)
//   hps_proto_origin        std::vector<std::int32_t>   0-based index of the origin: the particle
//                           (truth mode) / the Java track (java mode, later)
//
// `truth` mode (implemented): one proto track per MCParticle with at least `minHits`
// measurements (from particle_measurements_map, shared/no-truth measurements skipped), initial
// parameters = truth smeared at a PerigeeSurface centred on the Kalman beam spot (the framework-free
// hpsacts::makeTruthProtoTracks; unit tests cover the math).
//
// `java` mode (implemented, sequencer plan section 3b, config design 2026-12-12): one proto track
// per hps-java KalmanFullTracks track, with exactly Java's own hit content (clusterIndices through
// hps_cluster_to_measurement), sorted along the beam. The initial parameters are configurable
// (initialParameters): the track's AtPerigee state (java: HpsTrackParams conversion at the beam-spot
// perigee, covariance x javaCovInflation^2) or the truth of the matched particle smeared like the
// truth source (TruthSmeared). The start location is the AtPerigee state only (decided 2026-12-12,
// user: AtFirstHit is not needed). `hps_proto_origin[i]` = the Java track index. The
// framework-free hpsacts::makeJavaProtoTracks carries the logic; unit tests cover it.
//
// Beam spot (tracking frame): the AtPerigee TrackState reference points of hps_java_tracks ARE the
// Kalman beam spot (measured 2026-12-10: constant (-1.1, 0, 0) mm on the muon sample). Default:
// take it from the first AtPerigee state and assert constancy across tracks/events; the config
// override vector replaces the lookup (the states are still checked against it). The mismatch
// policy is configurable: warn or abort.
#include "hpsacts/HpsGeometry.h"
#include "hpsacts/HpsJavaProtoTracks.h"
#include "hpsacts/HpsLcioEventData.h"
#include "hpsacts/HpsTruthProtoTracks.h"

#include <ActsExamples/EventData/Measurement.hpp>
#include <ActsExamples/EventData/ProtoTrack.hpp>
#include <ActsExamples/EventData/SimParticle.hpp>
#include <ActsExamples/EventData/Track.hpp>
#include <ActsExamples/EventData/TruthMatching.hpp>
#include <ActsExamples/Framework/AlgorithmContext.hpp>
#include <ActsExamples/Framework/DataHandle.hpp>
#include <ActsExamples/Framework/IAlgorithm.hpp>
#include <ActsExamples/Framework/ProcessCode.hpp>

#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <Acts/Utilities/Logger.hpp>

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

namespace ActsExamples {
struct AlgorithmContext;
}

namespace hpsacts {

/// Where the proto tracks (the hit lists) come from.
enum class ProtoTrackSource {
  Truth,  ///< one per MCParticle, from the particle-measurements map (implemented)
  Java,   ///< one per hps-java KalmanFullTracks track, Java's own hits (implemented)
};

/// What to do when two AtPerigee reference points disagree.
enum class BeamSpotMismatch {
  Warn,  ///< count and continue
  Abort, ///< fail the event (default)
};

class HpsProtoTrackCreator final : public ActsExamples::IAlgorithm {
 public:
  struct Config {
    ProtoTrackSource source = ProtoTrackSource::Truth;
    /// Tracking geometry of the measurements (measurement index -> beam coordinate for sorting).
    std::shared_ptr<const HpsTrackingGeometry> geometry;
    /// Beam spot [mm, tracking frame]. beamSpotFromFile: take it from the first AtPerigee
    /// TrackState reference point (the default; the Kalman beam spot); otherwise use this vector,
    /// and check every AtPerigee point against it.
    bool beamSpotFromFile = true;
    Acts::Vector3 beamSpot = Acts::Vector3::Zero();
    /// Two AtPerigee reference points this far apart are a mismatch [mm]. LCIO stores floats:
    /// 1e-6 mm is above their precision and far below any real beam-spot change.
    double beamSpotTolerance = 1e-6;
    BeamSpotMismatch beamSpotMismatch = BeamSpotMismatch::Abort;
    // Whiteboard keys
    std::string inputParticles = "particles";
    std::string inputParticleMeasurementsMap = "particle_measurements_map";
    std::string inputMeasurements = "measurements";
    std::string inputJavaTracks = "hps_java_tracks";
    /// cluster -> measurement index map of HpsMeasurementMaker; java source only.
    std::string inputClusterToMeasurement = "hps_cluster_to_measurement";
    std::string outputProtoTracks = "hps_proto_tracks";
    std::string outputInitialParameters = "hps_initial_parameters";
    std::string outputProtoOrigin = "hps_proto_origin";
    // java-source settings (hpsacts::JavaSeedingConfig; see HpsJavaProtoTracks.h)
    /// Initial parameters of the java-source proto tracks: java TrackState or smeared truth
    /// of the matched particle. Truth source ignores this (it always smears truth).
    JavaSeedParameters initialParameters = JavaSeedParameters::TruthSmeared;
    /// Java-seed 5x5 parameter covariance scale (cov * javaCovInflation^2).
    double javaCovInflation = 10.;
    // truth-mode settings (hpsacts::TruthSeedingConfig; see HpsTruthProtoTracks.h)
    std::size_t minHits = 6;
    double sigmaD0 = 0.5;      ///< smearing [mm]
    double sigmaZ0 = 0.5;     ///< [mm]
    double sigmaPhi = 5e-3;   ///< [rad]
    double sigmaTheta = 5e-3; ///< [rad]
    double sigmaRelP = 0.05;  ///< fractional
    double covInflation = 10.;  ///< seed covariance = (inflation * sigma)^2
    double sigmaTime = 1000.;   ///< seed time sigma [ns]
    /// Base of the per-event smearing seed (the event number is mixed in: reproducible runs).
    std::uint64_t randomSeed = 20261210;
    /// Field for the vertex -> perigee propagation of displaced vertices (optional in this sample,
    /// where vertex == beam spot); the chain passes the field map it already has.
    std::shared_ptr<const Acts::MagneticFieldProvider> field;
    // finalize() checks (0 = no check)
    std::size_t expectedProtoTracks = 0;
    std::size_t expectedSharedMeasurements = 0;
    std::size_t expectedSeedFailures = 0;
  };

  HpsProtoTrackCreator(const Config& cfg, std::unique_ptr<const Acts::Logger> logger);

  ActsExamples::ProcessCode initialize() override;
  ActsExamples::ProcessCode execute(const ActsExamples::AlgorithmContext& ctx) const override;
  ActsExamples::ProcessCode finalize() override;

  const Config& config() const { return m_cfg; }

  // totals, for tests
  std::size_t nEvents() const { return m_nEvents.load(); }
  std::size_t nProtoTracks() const { return m_nProtoTracks.load(); }
  std::size_t nInitialParameters() const { return m_nInitialParameters.load(); }
  std::size_t nEventsWithProto() const { return m_nEventsWithProto.load(); }
  std::size_t nSharedMeasurements() const { return m_nSharedMeasurements.load(); }
  std::size_t nBelowMinHits() const { return m_nBelowMinHits.load(); }
  std::size_t nSeedFailures() const { return m_nSeedFailures.load(); }
  std::size_t nBeamSpotMismatches() const { return m_nBeamSpotMismatches.load(); }
  // java-source totals, for tests
  std::size_t nUnmappedHits() const { return m_nUnmappedHits.load(); }
  std::size_t nUnmappedClusters() const { return m_nUnmappedClusters.load(); }
  std::size_t nMissingPerigee() const { return m_nMissingPerigee.load(); }
  std::size_t nWithoutBLocal() const { return m_nWithoutBLocal.load(); }
  std::size_t nPivotMismatches() const { return m_nPivotMismatches.load(); }
  std::size_t nDuplicateMeasurements() const { return m_nDuplicateMeasurements.load(); }
  std::size_t nJavaSeeds() const { return m_nJavaSeeds.load(); }
  std::size_t nTruthSeeds() const { return m_nTruthSeeds.load(); }
  bool beamSpotFound() const { return m_beamSpotFound; }
  const Acts::Vector3& beamSpot() const { return m_beamSpot; }

 private:
  /// Establish / verify the beam spot from this event's AtPerigee reference points.
  /// Returns false on a fatal mismatch.
  bool updateBeamSpot(const JavaTrackContainer& tracks, std::size_t eventNumber) const;

  Config m_cfg;
  /// geometry id -> beam coordinate of the sensor centre [mm]; built in initialize()
  std::unordered_map<std::uint64_t, double> m_beamXByGeometryId;
  int m_beamAxis = 0;

  mutable std::mutex m_beamSpotMutex;
  mutable bool m_beamSpotFound = false;
  mutable Acts::Vector3 m_beamSpot = Acts::Vector3::Zero();

  mutable std::atomic<std::size_t> m_nEvents{0};
  mutable std::atomic<std::size_t> m_nProtoTracks{0};
  mutable std::atomic<std::size_t> m_nInitialParameters{0};
  mutable std::atomic<std::size_t> m_nEventsWithProto{0};
  mutable std::atomic<std::size_t> m_nSharedMeasurements{0};
  mutable std::atomic<std::size_t> m_nBelowMinHits{0};
  mutable std::atomic<std::size_t> m_nSeedFailures{0};
  mutable std::atomic<std::size_t> m_nBeamSpotMismatches{0};
  mutable std::atomic<std::size_t> m_nUnmappedHits{0};
  mutable std::atomic<std::size_t> m_nUnmappedClusters{0};
  mutable std::atomic<std::size_t> m_nMissingPerigee{0};
  mutable std::atomic<std::size_t> m_nWithoutBLocal{0};
  mutable std::atomic<std::size_t> m_nPivotMismatches{0};
  mutable std::atomic<std::size_t> m_nDuplicateMeasurements{0};
  mutable std::atomic<std::size_t> m_nJavaSeeds{0};
  mutable std::atomic<std::size_t> m_nTruthSeeds{0};

  ActsExamples::ReadDataHandle<ActsExamples::SimParticleContainer> m_particles{this,
                                                                                "Particles"};
  ActsExamples::ReadDataHandle<ActsExamples::ParticleMeasurementsMap>
      m_particleMeasurementsMap{this, "ParticleMeasurementsMap"};
  ActsExamples::ReadDataHandle<ActsExamples::MeasurementContainer> m_measurements{this,
                                                                                   "Measurements"};
  ActsExamples::ReadDataHandle<JavaTrackContainer> m_javaTracks{this, "JavaTracks"};
  ActsExamples::ReadDataHandle<std::vector<std::int32_t>> m_clusterToMeasurement{
      this, "ClusterToMeasurement"};
  ActsExamples::WriteDataHandle<ActsExamples::ProtoTrackContainer> m_protoTracks{this,
                                                                                  "ProtoTracks"};
  ActsExamples::WriteDataHandle<ActsExamples::TrackParametersContainer> m_initialParameters{
      this, "InitialTrackParameters"};
  ActsExamples::WriteDataHandle<std::vector<std::int32_t>> m_protoOrigin{this, "ProtoOrigin"};
};

}  // namespace hpsacts
