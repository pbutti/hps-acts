#pragma once
// HpsMeasurementMaker: attaches the hps-java strip clusters of the whiteboard to the ACTS sensor
// surfaces (sequencer plan section 3b, Components 2). This is the hit-to-surface attachment step of
// the refit chain: hps-acts does NOT make measurements in the reader, so re-mapping with another
// geometry, misalignment or tolerance never re-reads the file.
//
// Per event it writes:
//   measurements             ActsExamples::MeasurementContainer   1D, eBoundLoc0 (u), cluster order
//   measurement_particles_map ActsExamples::MeasurementParticlesMap  measurement index -> SimBarcode
//   particle_measurements_map ActsExamples::ParticleMeasurementsMap  inverted map
//   hps_cluster_to_measurement std::vector<std::int32_t>          cluster index -> measurement index
//                            (-1: dropped by the mapper's drop policy)
//
// Measurement indices are positions in the container (what ProtoTracks of the ACTS fitter expect,
// TrackFittingAlgorithm.cpp); the ACTS fitter builds its IndexSourceLinks from them itself.
// The barcode convention is the reader's: MCParticle collection index + 1.
//
// The mapping itself is the framework-free hpsacts::HpsMeasurementMapper (mapper tests cover it);
// this algorithm is the thin Sequencer wrapper plus statistics and a drop-count check.
#include "hpsacts/HpsGeometry.h"
#include "hpsacts/HpsLcioEventData.h"
#include "hpsacts/HpsMeasurementMapper.h"

#include <ActsExamples/EventData/Measurement.hpp>
#include <ActsExamples/EventData/TruthMatching.hpp>
#include <ActsExamples/Framework/AlgorithmContext.hpp>
#include <ActsExamples/Framework/DataHandle.hpp>
#include <ActsExamples/Framework/IAlgorithm.hpp>
#include <ActsExamples/Framework/ProcessCode.hpp>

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

class HpsMeasurementMaker final : public ActsExamples::IAlgorithm {
 public:
  struct Config {
    /// The tracking geometry whose sensor surfaces the clusters attach to. From Python:
    /// `cfg.geometry = hpsacts.buildTrackingGeometry("..._geometry.json")` (tracking frame).
    std::shared_ptr<const HpsTrackingGeometry> geometry;
    /// Whiteboard keys
    std::string inputClusters = "hps_clusters";
    std::string inputClusterTruth = "hps_cluster_truth";
    std::string outputMeasurements = "measurements";
    std::string outputMeasurementParticlesMap = "measurement_particles_map";
    std::string outputParticleMeasurementsMap = "particle_measurements_map";
    std::string outputClusterToMeasurement = "hps_cluster_to_measurement";
    // Mapper settings (HpsMeasurementMapper::Config); the defaults are the mapper's.
    /// |w| above this flags the cluster as off-plane [mm]
    double planeTolerance = 0.005;
    /// Absolute tolerance added on each side of the bounds [mm]
    double boundsTolerance = 0.0;
    /// finalize() aborts when the number of dropped clusters differs (the drop policy drops
    /// unknown-sensor and bad-variance clusters; 0 = any drop is an error, the v10-dev numbers).
    std::size_t expectedDropped = 0;
    /// finalize() aborts when more measurements carry a quality flag than this (off-plane,
    /// outside bounds; they are kept by the default drop policy). 0 = none allowed.
    std::size_t expectedFlagged = 0;
  };

  HpsMeasurementMaker(const Config& cfg, std::unique_ptr<const Acts::Logger> logger);

  ActsExamples::ProcessCode initialize() override;
  ActsExamples::ProcessCode execute(const ActsExamples::AlgorithmContext& ctx) const override;
  ActsExamples::ProcessCode finalize() override;

  const Config& config() const { return m_cfg; }

  // totals, for tests
  std::size_t nMeasurements() const { return m_nMeasurements.load(); }
  std::size_t nDropped() const { return m_nDropped.load(); }
  std::size_t nFlagged() const { return m_nFlagged.load(); }
  double maxAbsW() const { return m_maxAbsW.load(); }

 private:
  Config m_cfg;
  std::unique_ptr<HpsMeasurementMapper> m_mapper;

  mutable std::mutex m_statsMutex;
  mutable MapperStats m_stats;
  mutable std::atomic<std::size_t> m_nMeasurements{0};
  mutable std::atomic<std::size_t> m_nDropped{0};
  mutable std::atomic<std::size_t> m_nFlagged{0};
  mutable std::atomic<double> m_maxAbsW{0.0};

  ActsExamples::ReadDataHandle<ClusterContainer> m_clusters{this, "Clusters"};
  ActsExamples::ReadDataHandle<ClusterTruthContainer> m_clusterTruth{this, "ClusterTruth"};
  ActsExamples::WriteDataHandle<ActsExamples::MeasurementContainer> m_measurements{
      this, "Measurements"};
  ActsExamples::WriteDataHandle<ActsExamples::MeasurementParticlesMap>
      m_measurementParticlesMap{this, "MeasurementParticlesMap"};
  ActsExamples::WriteDataHandle<ActsExamples::ParticleMeasurementsMap>
      m_particleMeasurementsMap{this, "ParticleMeasurementsMap"};
  ActsExamples::WriteDataHandle<std::vector<std::int32_t>> m_clusterToMeasurement{
      this, "ClusterToMeasurement"};
};

}  // namespace hpsacts
