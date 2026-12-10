#include "hpsacts/algorithms/HpsMeasurementMaker.h"

#include <ActsExamples/EventData/Measurement.hpp>
#include <ActsExamples/EventData/TruthMatching.hpp>

#include <Acts/Geometry/GeometryContext.hpp>

#include <array>
#include <format>
#include <stdexcept>
#include <thread>

namespace hpsacts {

HpsMeasurementMaker::HpsMeasurementMaker(const Config& cfg,
                                         std::unique_ptr<const Acts::Logger> logger)
    : ActsExamples::IAlgorithm("HpsMeasurementMaker", std::move(logger)), m_cfg(cfg) {
  if (m_cfg.geometry == nullptr) {
    throw std::invalid_argument(
        "HpsMeasurementMaker: no tracking geometry given (Config::geometry)");
  }
  // The mapper reads nothing from the geometry but the sensor lookup (surfaces + geometry ids) and
  // the frame; re-derive both from the tracking geometry on every initialize.

  // Handle keys from the constructor (the stock pattern): the Sequencer checks the whiteboard
  // consistency of every element's handles when it is ADDED, before initialize() runs.
  m_clusters.initialize(m_cfg.inputClusters);
  m_clusterTruth.initialize(m_cfg.inputClusterTruth);
  m_measurements.initialize(m_cfg.outputMeasurements);
  m_measurementParticlesMap.initialize(m_cfg.outputMeasurementParticlesMap);
  m_particleMeasurementsMap.initialize(m_cfg.outputParticleMeasurementsMap);
  m_clusterToMeasurement.initialize(m_cfg.outputClusterToMeasurement);
}

ActsExamples::ProcessCode HpsMeasurementMaker::initialize() {
  HpsMeasurementMapper::Config mapperCfg;
  mapperCfg.planeTolerance = m_cfg.planeTolerance;
  mapperCfg.boundsTolerance = m_cfg.boundsTolerance;
  m_mapper = std::make_unique<HpsMeasurementMapper>(
      mapperCfg,
      std::make_shared<SensorLookup>(SensorLookup::fromTrackingGeometry(*m_cfg.geometry)));

  ACTS_INFO("mapping clusters onto " << m_mapper->lookup().size() << " sensors, plane tolerance "
                                     << m_cfg.planeTolerance << " mm"
                                     << (m_cfg.geometry->frame == Frame::Tracking
                                             ? " (tracking frame)"
                                             : " (detector frame)"));
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsMeasurementMaker::execute(
    const ActsExamples::AlgorithmContext& ctx) const {
  const auto& clusters = m_clusters(ctx);
  const auto& truth = m_clusterTruth(ctx);

  // No alignment: the HPS geometry context is nominal.
  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();

  ActsExamples::MeasurementContainer measurements;
  std::vector<std::int32_t> clusterToMeasurement(clusters.size(), -1);
  ActsExamples::MeasurementParticlesMap measurementParticlesMap;

  std::size_t nFlagged = 0;
  MapperStats eventStats;
  const auto mapped = m_mapper->mapAll(clusters, gctx, &eventStats);
  for (const auto& m : mapped) {
    if (!m.ok()) {
      ++nFlagged;
    }
    const std::array<Acts::BoundIndices, 1> subspace{Acts::eBoundLoc0};
    Acts::Vector<1> par;
    par[0] = m.loc0;
    Acts::SquareMatrix<1> cov;
    cov(0, 0) = m.varLoc0;
    auto meas = measurements.emplaceMeasurement<1>(m.geoId, subspace, par, cov);
    clusterToMeasurement.at(m.index) = static_cast<std::int32_t>(meas.index());
    // truth: measurement index -> particle barcodes (reader convention: collection index + 1)
    for (std::uint32_t particle : truth.at(m.index).particles) {
      measurementParticlesMap.emplace(
          meas.index(),
          ActsExamples::SimBarcode().withParticle(static_cast<std::uint64_t>(particle) + 1));
    }
  }

  // statistics
  {
    std::lock_guard<std::mutex> lock(m_statsMutex);
    m_stats += eventStats;
  }
  m_nMeasurements += measurements.size();
  m_nDropped += eventStats.nDropped;
  m_nFlagged += nFlagged;
  for (const auto& m : mapped) {
    const double w = std::abs(m.w);
    double current = m_maxAbsW.load();
    while (w > current && !m_maxAbsW.compare_exchange_weak(current, w)) {
    }
  }

  m_measurements(ctx, std::move(measurements));
  // invert BEFORE the move (bug fixed 2026-12-10: the particle-measurements map was always empty,
  // because it was inverted from the moved-from map; nothing consumed it in the skeleton chain)
  auto particleMeasurementsMap =
      ActsExamples::invertIndexMultimap<ActsExamples::SimBarcode>(measurementParticlesMap);
  m_measurementParticlesMap(ctx, std::move(measurementParticlesMap));
  m_particleMeasurementsMap(ctx, std::move(particleMeasurementsMap));
  m_clusterToMeasurement(ctx, std::move(clusterToMeasurement));
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsMeasurementMaker::finalize() {
  {
    std::lock_guard<std::mutex> lock(m_statsMutex);
    ACTS_INFO("measurement maker: " << m_stats.summary());
  }
  ACTS_INFO("measurement maker totals: " << m_nMeasurements.load() << " measurements, "
                                         << m_nDropped.load() << " dropped, "
                                         << m_nFlagged.load() << " flagged, max |w| "
                                         << m_maxAbsW.load() << " mm");
  bool ok = true;
  if (m_cfg.expectedDropped != m_nDropped.load()) {
    ACTS_ERROR("expected " << m_cfg.expectedDropped << " dropped clusters, got "
                            << m_nDropped.load());
    ok = false;
  }
  if (m_cfg.expectedFlagged < m_nFlagged.load()) {
    ACTS_ERROR("expected at most " << m_cfg.expectedFlagged << " flagged measurements, got "
                                   << m_nFlagged.load());
    ok = false;
  }
  if (!ok) {
    return ActsExamples::ProcessCode::ABORT;
  }
  ACTS_INFO("MEASUREMENT MAKER PASSED");
  return ActsExamples::ProcessCode::SUCCESS;
}

}  // namespace hpsacts
