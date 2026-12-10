#pragma once
// HpsRefitCheckAlgorithm: the printed validation of the HPS refit chain (sequencer plan section 3b,
// milestone 1: geometry/field/material/conventions via truth). It consumes the fitted tracks of the
// stock TrackFittingAlgorithm plus the truth and the hps-java reference, accumulates the numbers
// the plan asks for, prints a summary in finalize() and aborts on configured mismatches.
//
// Per fitted track (matched to its truth particle by the measurement indices in its track states,
// like ActsExamples::identifyContributingParticles; truth proto tracks are measurement-disjoint):
//   - fit success accounting (proto tracks in vs fitted tracks out; a fit that failed leaves no
//     track in the output container - the failure reason itself is only logged by the fitter);
//   - chi2/ndf, and the pulls (fitted - truth) / sigma_fit of the five perigee parameters + time;
//     the truth reference is the exact (unsmeared) MCParticle at the beam-spot perigee
//     (hpsacts::truthParametersAtPerigee), the same surface the fitter reports on;
//   - the comparison with the same particle's hps-java KalmanFullTracks track: the AtPerigee
//     TrackState converted with hpsacts::lcioToActs (bLocal from the file, FieldSign charge) at the
//     same perigee, so ACTS and Java parameters compare parameter by parameter in ACTS units, plus
//     chi2/ndf of both.
//
// The full per-track ROOT tree of plan Component 6 (HpsFitComparisonWriter) is a follow-up; this is
// the printed summary plus the numbers the chain and CTest assert on.
#include "hpsacts/HpsLcioEventData.h"

#include <ActsExamples/EventData/ProtoTrack.hpp>
#include <ActsExamples/EventData/SimParticle.hpp>
#include <ActsExamples/EventData/Track.hpp>
#include <ActsExamples/EventData/TruthMatching.hpp>
#include <ActsExamples/Framework/AlgorithmContext.hpp>
#include <ActsExamples/Framework/DataHandle.hpp>
#include <ActsExamples/Framework/IAlgorithm.hpp>
#include <ActsExamples/Framework/ProcessCode.hpp>

#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <Acts/MagneticField/MagneticFieldProvider.hpp>
#include <Acts/Utilities/Logger.hpp>

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace ActsExamples {
struct AlgorithmContext;
}

namespace hpsacts {

class HpsRefitCheckAlgorithm final : public ActsExamples::IAlgorithm {
 public:
  struct Config {
    // Whiteboard keys
    std::string inputTracks = "tracks";
    std::string inputProtoTracks = "hps_proto_tracks";
    std::string inputProtoOrigin = "hps_proto_origin";
    std::string inputParticles = "particles";
    std::string inputMeasurementParticlesMap = "measurement_particles_map";
    std::string inputJavaTracks = "hps_java_tracks";
    /// The Kalman beam spot [mm, tracking frame]: the perigee of the truth reference and of the
    /// Java AtPerigee comparison. Must match the fitter's referenceSurface and the creator's.
    Acts::Vector3 beamSpot = Acts::Vector3::Zero();
    /// Field for the truth reference of displaced vertices (vertex == beam spot here, so it is
    /// only a fallback; pass the chain's field map anyway).
    std::shared_ptr<const Acts::MagneticFieldProvider> field;
    // finalize() checks (0 = no check)
    std::size_t expectedFittedTracks = 0;
    std::size_t expectedFitFailures = 0;
    /// A fitted track whose majority-particle match cannot be resolved is fatal (truth seeds are
    /// measurement-disjoint); counting them is for unexpected inputs.
    std::size_t expectedUnmatchedTracks = 0;
  };

  HpsRefitCheckAlgorithm(const Config& cfg, std::unique_ptr<const Acts::Logger> logger);

  ActsExamples::ProcessCode initialize() override;
  ActsExamples::ProcessCode execute(const ActsExamples::AlgorithmContext& ctx) const override;
  ActsExamples::ProcessCode finalize() override;

  const Config& config() const { return m_cfg; }

  // totals, for tests and the chain
  std::size_t nEvents() const { return m_nEvents.load(); }
  std::size_t nProtoTracks() const { return m_nProtoTracks.load(); }
  std::size_t nFittedTracks() const { return m_nFittedTracks.load(); }
  std::size_t nFitFailures() const { return m_nFitFailures.load(); }
  std::size_t nUnmatchedTracks() const { return m_nUnmatchedTracks.load(); }
  std::size_t nJavaCompared() const { return m_nJavaCompared.load(); }
  std::size_t nJavaWithoutPerigee() const { return m_nJavaWithoutPerigee.load(); }

 private:
  Config m_cfg;

  mutable std::mutex m_statsMutex;
  /// per-track samples for the finalize() summary: chi2/ndf, ndf, 6 pulls, 5 Java parameter
  /// differences (fitted - java), the pair (chi2/ndf acts, chi2/ndf java) of every compared pair
  mutable std::vector<double> m_chi2PerNdf, m_ndf;
  mutable std::vector<double> m_pulls[6];
  mutable std::vector<double> m_javaDiff[5];
  mutable std::vector<double> m_javaChi2PerNdf, m_actsChi2PerNdfCompared;
  mutable std::vector<double> m_pullsCompared[6];

  mutable std::atomic<std::size_t> m_nEvents{0};
  mutable std::atomic<std::size_t> m_nProtoTracks{0};
  mutable std::atomic<std::size_t> m_nFittedTracks{0};
  mutable std::atomic<std::size_t> m_nFitFailures{0};
  mutable std::atomic<std::size_t> m_nUnmatchedTracks{0};
  mutable std::atomic<std::size_t> m_nJavaCompared{0};
  mutable std::atomic<std::size_t> m_nJavaWithoutPerigee{0};

  ActsExamples::ReadDataHandle<ActsExamples::ConstTrackContainer> m_tracks{this, "Tracks"};
  ActsExamples::ReadDataHandle<ActsExamples::ProtoTrackContainer> m_protoTracks{this,
                                                                                "ProtoTracks"};
  ActsExamples::ReadDataHandle<std::vector<std::int32_t>> m_protoOrigin{this, "ProtoOrigin"};
  ActsExamples::ReadDataHandle<ActsExamples::SimParticleContainer> m_particles{this, "Particles"};
  ActsExamples::ReadDataHandle<ActsExamples::MeasurementParticlesMap>
      m_measurementParticlesMap{this, "MeasurementParticlesMap"};
  ActsExamples::ReadDataHandle<JavaTrackContainer> m_javaTracks{this, "JavaTracks"};
};

}  // namespace hpsacts
