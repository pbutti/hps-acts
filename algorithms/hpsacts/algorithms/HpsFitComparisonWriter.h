#pragma once
// HpsFitComparisonWriter: the standing monitoring of the HPS refit chain (sequencer plan section
// 3b, Component 6). It turns the printed validation of HpsRefitCheckAlgorithm into ntuples plus a
// fixed-key JSON summary, so every chain change (another java source, the CKF, another geometry /
// material / field) gets the same validation numbers automatically.
//
// Per event it reads the fitted tracks of the stock TrackFittingAlgorithm and everything needed to
// reference them, and appends to two ROOT trees:
//   "tracks"  one row per fitted track:
//       run / event / eventIndex / trackIndex, java track index, particle barcode,
//       hit count, ACTS fitted parameters + covariance at the perigee, the exact truth parameters
//       at the same perigee (hpsacts::truthParametersAtPerigee), the Java AtPerigee parameters
//       + covariance converted through hpsacts::lcioToActs (stored bLocal), chi2 / ndf of both
//       (Java convention nHits - 5 AND ACTS nDoF - 5), pulls ACTS-vs-truth and Java-vs-truth.
//   "hits"    one row per measurement of a fitted track:
//       track reference, measurement / cluster index, sensor + layer (from the geometry),
//       local u residual (measurement - fitted smoothed state) and its pull, the same residual
//       against the Java track state on that sensor (where the Java track has the hit), and the
//       cluster-vs-simhit residuals in u and w on that sensor (SimTrackerHit positions come from
//       the reader's hps_sim_hits; the sim hit of the cluster is the one closest in u).
//
// At finalize() it prints the same aggregates and writes them as JSON (Config::summaryPath,
// default: the root file path with .root replaced by .json). The JSON key names are fixed so
// numbers can be diffed between runs and encoded in CTest:
//   nEvents, nProtoTracks, nFittedTracks, nFitFailures, nUnmatchedTracks, nJavaCompared, nHits,
//   nHitsWithJavaState, nHitsWithSimHit, nBadPulls, nTracksWithoutReferenceSurface,
//   nHitsMismatchJava (fitted tracks whose ACTS nHits differs from the matched Java track's
//   nHits = ndf + 5; 0 on java-source chains by construction, the Java-dropped hits on truth),
//   pullsActsVsTruth.<param>.{mean,rms,median,q05,q95,min,max,n}   (d0,z0,phi,theta,qOverP,t)
//   pullsJavaVsTruth.<param>.{...}                                 (d0,z0,phi,theta,qOverP)
//   chi2PerNdf.{acts,actsHitsConvention,java,actsOfJavaCompared}.{...}
//   actsVsJava.<param>.{mean,rms,n}
//   clusterVsSimhit.perSensor.<sensorId>.{layer,moduleLayer,n,uMean,uRms,wMean,wRms}
//   clusterVsSimhit.perLayer.<layer>.{...}
//
// The writer does bookkeeping only: no physics analysis beyond the definitions above. It carries
// no finalize() checks of its own (HpsRefitCheckAlgorithm stays the CTest expectation holder);
// a track it cannot reference is counted and warned, not fatal.
//
// ROOT I/O is a plain TFile + TTree, linked against the ROOT of the environment (LCG). The
// ROOT types live behind a pimpl (RootIo) so that this header - and the pybind bindings - stay
// ROOT-free. Built only where CMake found ROOT (HPSACTS_HAVE_ROOT).
#include "hpsacts/HpsGeometry.h"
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
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace ActsExamples {
struct AlgorithmContext;
}

namespace hpsacts {

class HpsMeasurementMapper;

class HpsFitComparisonWriter final : public ActsExamples::IAlgorithm {
 public:
  struct Config {
    /// Output ROOT file (the two trees); directories are created.
    std::string filePath = "hps_fit_comparison.root";
    /// Output JSON summary; empty: the root file path with .root replaced by .json.
    std::string summaryPath = "";
    /// The tracking geometry: sensor / layer of every measurement, and the frame the mapper
    /// rotates the detector-frame cluster and sim-hit positions into.
    std::shared_ptr<const HpsTrackingGeometry> geometry;
    /// The Kalman beam spot [mm, tracking frame]: the perigee of the truth reference and of the
    /// Java AtPerigee comparison. Must match the fitter's referenceSurface and the creator's.
    Acts::Vector3 beamSpot = Acts::Vector3::Zero();
    /// Field for the truth reference of displaced vertices (vertex == beam spot here; the chain
    /// passes the field map it already has).
    std::shared_ptr<const Acts::MagneticFieldProvider> field;
    /// A Java per-site state this close to a sensor plane counts as being on that sensor [mm]
    /// (the reference point is the Java helix's intersection with its own sensor plane; LCIO
    /// floats are precise to ~1e-4 mm, so 1 mm accepts only same-plane states).
    double javaStatePlaneTolerance = 1.0;
    // Whiteboard keys
    std::string inputTracks = "tracks";
    std::string inputProtoTracks = "hps_proto_tracks";
    std::string inputProtoOrigin = "hps_proto_origin";
    std::string inputParticles = "particles";
    std::string inputMeasurementParticlesMap = "measurement_particles_map";
    std::string inputJavaTracks = "hps_java_tracks";
    std::string inputClusters = "hps_clusters";
    std::string inputClusterTruth = "hps_cluster_truth";
    std::string inputClusterToMeasurement = "hps_cluster_to_measurement";
    std::string inputSimHits = "hps_sim_hits";
    std::string inputEventInfo = "hps_event_info";
  };

  HpsFitComparisonWriter(const Config& cfg, std::unique_ptr<const Acts::Logger> logger);
  ~HpsFitComparisonWriter() override;

  ActsExamples::ProcessCode initialize() override;
  ActsExamples::ProcessCode execute(const ActsExamples::AlgorithmContext& ctx) const override;
  ActsExamples::ProcessCode finalize() override;

  const Config& config() const { return m_cfg; }

  // totals, for the chain print (the JSON carries the full set)
  std::size_t nEvents() const { return m_nEvents.load(); }
  std::size_t nFittedTracks() const { return m_nFittedTracks.load(); }
  std::size_t nJavaCompared() const { return m_nJavaCompared.load(); }
  std::size_t nHits() const { return m_nHits.load(); }
  std::size_t nHitsMismatchJava() const { return m_nHitsMismatchJava.load(); }
  /// The JSON summary path as used by finalize().
  std::string summaryPath() const;

 private:
  /// TFile + TTree (defined in the .cxx; keeps this header ROOT-free).
  struct RootIo;

  Config m_cfg;
  std::unique_ptr<RootIo> m_root;
  /// The mapper of the maker (same config = same measurement values); built in initialize().
  std::unique_ptr<HpsMeasurementMapper> m_mapper;

  mutable std::mutex m_mutex;  // serializes tree filling and the aggregate samples

  // per-run aggregates of the finalize() summary
  mutable std::vector<double> m_pullsActs[6];   ///< ACTS vs truth, (d0,z0,phi,theta,q/p,t)
  mutable std::vector<double> m_pullsJava[5];   ///< Java vs truth, (d0,z0,phi,theta,q/p)
  mutable std::vector<double> m_javaDiff[5];    ///< fitted - java (ACTS units)
  mutable std::vector<double> m_chi2PerNdfActs;         ///< nDoF - 5
  mutable std::vector<double> m_chi2PerNdfHits;         ///< nHits - 5 (the hps-java convention)
  mutable std::vector<double> m_chi2PerNdfActsCompared; ///< ACTS chi2/ndf of the Java-compared
  mutable std::vector<double> m_chi2PerNdfJava;
  /// sensor id -> cluster-vs-simhit residuals in u and w (over the rows of the hits tree)
  mutable std::map<std::int64_t, std::vector<double>> m_simResU, m_simResW;
  /// sensor layer -> the same
  mutable std::map<int, std::vector<double>> m_simResUByLayer, m_simResWByLayer;
  /// sensor id -> (layer, module layer) of the JSON per_sensor block
  mutable std::map<std::int64_t, std::pair<int, int>> m_sensorLayers;

  mutable std::atomic<std::size_t> m_nEvents{0};
  mutable std::atomic<std::size_t> m_nProtoTracks{0};
  mutable std::atomic<std::size_t> m_nFittedTracks{0};
  mutable std::atomic<std::size_t> m_nFitFailures{0};
  mutable std::atomic<std::size_t> m_nUnmatchedTracks{0};
  /// fitted tracks without a reference surface (row written with fitStatus = 1, no parameters)
  mutable std::atomic<std::size_t> m_nNoReferenceSurface{0};
  mutable std::atomic<std::size_t> m_nJavaCompared{0};
  mutable std::atomic<std::size_t> m_nHitsMismatchJava{0};
  mutable std::atomic<std::size_t> m_nHits{0};
  mutable std::atomic<std::size_t> m_nHitsWithJavaState{0};
  mutable std::atomic<std::size_t> m_nHitsWithSimHit{0};
  /// hits whose pull denominator (varMeas - varSmoothed) was <= 0: pull written as 0
  mutable std::atomic<std::size_t> m_nBadPulls{0};

  ActsExamples::ReadDataHandle<ActsExamples::ConstTrackContainer> m_tracks{this, "Tracks"};
  ActsExamples::ReadDataHandle<ActsExamples::ProtoTrackContainer> m_protoTracks{this,
                                                                                "ProtoTracks"};
  ActsExamples::ReadDataHandle<std::vector<std::int32_t>> m_protoOrigin{this, "ProtoOrigin"};
  ActsExamples::ReadDataHandle<ActsExamples::SimParticleContainer> m_particles{this, "Particles"};
  ActsExamples::ReadDataHandle<ActsExamples::MeasurementParticlesMap>
      m_measurementParticlesMap{this, "MeasurementParticlesMap"};
  ActsExamples::ReadDataHandle<JavaTrackContainer> m_javaTracks{this, "JavaTracks"};
  ActsExamples::ReadDataHandle<ClusterContainer> m_clusters{this, "Clusters"};
  ActsExamples::ReadDataHandle<ClusterTruthContainer> m_clusterTruth{this, "ClusterTruth"};
  ActsExamples::ReadDataHandle<std::vector<std::int32_t>> m_clusterToMeasurement{
      this, "ClusterToMeasurement"};
  ActsExamples::ReadDataHandle<SimHitContainer> m_simHits{this, "SimHits"};
  ActsExamples::ReadDataHandle<HpsEventInfo> m_eventInfo{this, "EventInfo"};
};

}  // namespace hpsacts
