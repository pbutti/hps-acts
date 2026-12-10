#include "hpsacts/algorithms/HpsProtoTrackCreator.h"

#include <ActsExamples/Framework/WhiteBoard.hpp>

#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Geometry/GeometryIdentifier.hpp>

#include "hpsacts/HpsTrackStateLocation.h"

#include <format>
#include <stdexcept>
#include <utility>

namespace hpsacts {

HpsProtoTrackCreator::HpsProtoTrackCreator(const Config& cfg,
                                           std::unique_ptr<const Acts::Logger> logger)
    : ActsExamples::IAlgorithm("HpsProtoTrackCreator", std::move(logger)), m_cfg(cfg) {
  if (m_cfg.source == ProtoTrackSource::Java) {
    // decided 2026-12-10: truth first, java second on the same refit chain
    throw std::invalid_argument(
        "HpsProtoTrackCreator: source 'java' is not implemented yet (the truth source is; the "
        "java source seeds from a configurable Java TrackState, default AtFirstHit, with an "
        "inflated Java covariance - sequencer plan section 3b, Component 4)");
  }
  if (m_cfg.geometry == nullptr) {
    throw std::invalid_argument(
        "HpsProtoTrackCreator: no tracking geometry given (Config::geometry)");
  }

  // Handle keys from the constructor (the stock pattern): the Sequencer checks the whiteboard
  // consistency of every element's handles when it is ADDED, before initialize() runs.
  m_particles.initialize(m_cfg.inputParticles);
  m_particleMeasurementsMap.initialize(m_cfg.inputParticleMeasurementsMap);
  m_measurements.initialize(m_cfg.inputMeasurements);
  m_javaTracks.initialize(m_cfg.inputJavaTracks);
  m_protoTracks.initialize(m_cfg.outputProtoTracks);
  m_initialParameters.initialize(m_cfg.outputInitialParameters);
  m_protoOrigin.initialize(m_cfg.outputProtoOrigin);
}

ActsExamples::ProcessCode HpsProtoTrackCreator::initialize() {
  // measurement index -> beam coordinate: the sensor centre along the beam axis of the geometry's
  // frame (x_trk for the default tracking-frame build). The measurements carry their geometry id.
  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  m_beamAxis = beamAxisIndex(m_cfg.geometry->frame);
  for (const auto& element : m_cfg.geometry->elements) {
    m_beamXByGeometryId.emplace(element->surface().geometryId().value(),
                                element->surface().center(gctx)[m_beamAxis]);
  }
  if (m_cfg.minHits < 6) {
    ACTS_WARNING("minHits = " << m_cfg.minHits << " is below the ACTS fitter's minimum of 5 "
                              << "measurements; expect fit failures");
  }
  ACTS_INFO("proto track creator: source "
            << (m_cfg.source == ProtoTrackSource::Truth ? "truth" : "java") << ", minHits "
            << m_cfg.minHits << ", beam spot "
            << (m_cfg.beamSpotFromFile ? "from the first AtPerigee state" : "from config"));
  return ActsExamples::ProcessCode::SUCCESS;
}

bool HpsProtoTrackCreator::updateBeamSpot(const JavaTrackContainer& tracks,
                                          std::size_t eventNumber) const {
  std::lock_guard<std::mutex> lock(m_beamSpotMutex);
  for (const auto& track : tracks) {
    for (const auto& state : track.states) {
      if (state.location != toLcio(TrackStateLocation::AtPerigee)) {
        continue;
      }
      const Acts::Vector3 ref(state.referencePoint[0], state.referencePoint[1],
                              state.referencePoint[2]);
      if (!m_beamSpotFound) {
        if (m_cfg.beamSpotFromFile) {
          m_beamSpot = ref;
          m_beamSpotFound = true;
          ACTS_INFO("beam spot from the first AtPerigee state (event "
                    << eventNumber << "): (" << m_beamSpot.x() << ", " << m_beamSpot.y() << ", "
                    << m_beamSpot.z() << ") mm");
        } else {
          m_beamSpotFound = true;  // the config override is the beam spot from the start
          m_beamSpot = m_cfg.beamSpot;
          ACTS_INFO("beam spot from config: (" << m_beamSpot.x() << ", " << m_beamSpot.y() << ", "
                                              << m_beamSpot.z() << ") mm");
        }
      }
      if ((ref - m_beamSpot).norm() > std::abs(m_cfg.beamSpotTolerance)) {
        m_nBeamSpotMismatches += 1;
        const double norm = (ref - m_beamSpot).norm();
        if (m_cfg.beamSpotMismatch == BeamSpotMismatch::Abort) {
          ACTS_ERROR("event " << eventNumber << ": AtPerigee reference point ("
                              << ref.x() << ", " << ref.y() << ", " << ref.z()
                              << ") mm is " << norm << " mm from the beam spot ("
                              << m_beamSpot.x() << ", " << m_beamSpot.y() << ", "
                              << m_beamSpot.z() << ") mm: the Kalman beam spot moved; "
                              << "configure Config::beamSpot for this file");
          return false;
        }
        ACTS_WARNING("event " << eventNumber << ": AtPerigee reference point " << norm
                              << " mm from the beam spot (warning policy; "
                              << m_nBeamSpotMismatches.load() << " so far)");
      }
    }
  }
  return true;
}

ActsExamples::ProcessCode HpsProtoTrackCreator::execute(
    const ActsExamples::AlgorithmContext& ctx) const {
  const auto& particles = m_particles(ctx);
  const auto& particleMeasurementsMap = m_particleMeasurementsMap(ctx);
  const auto& measurements = m_measurements(ctx);
  const auto& javaTracks = m_javaTracks(ctx);

  if (!updateBeamSpot(javaTracks, ctx.eventNumber)) {
    return ActsExamples::ProcessCode::ABORT;
  }

  // TruthSeedingInput: particles (barcode = index + 1), the particle-measurements map as plain
  // pairs, and the beam coordinate of every measurement (its sensor centre).
  TruthSeedingInput input;
  input.particles.reserve(particles.size());
  for (const auto& particle : particles) {
    input.particles.push_back(TruthSeedParticle{particle.position(), particle.momentum(),
                                                particle.charge(), particle.time()});
  }
  input.particleMeasurements.reserve(particleMeasurementsMap.size());
  for (const auto& [barcode, index] : particleMeasurementsMap) {
    input.particleMeasurements.emplace_back(barcode.particle(), index);
  }
  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  input.measurementBeamX.reserve(measurements.size());
  std::size_t nUnknownGeometry = 0;
  for (std::size_t i = 0; i < measurements.size(); ++i) {
    const std::uint64_t geoId = measurements.getMeasurement(i).geometryId().value();
    const auto it = m_beamXByGeometryId.find(geoId);
    if (it == m_beamXByGeometryId.end()) {
      ++nUnknownGeometry;
      input.measurementBeamX.push_back(0.);
      continue;
    }
    input.measurementBeamX.push_back(it->second);
  }
  if (nUnknownGeometry > 0) {
    ACTS_WARNING("event " << ctx.eventNumber << ": " << nUnknownGeometry << " of "
                          << measurements.size()
                          << " measurements have a geometry id unknown to the tracking geometry");
  }

  TruthSeedingConfig seedCfg;
  {
    std::lock_guard<std::mutex> lock(m_beamSpotMutex);
    if (!m_beamSpotFound) {
      ACTS_ERROR("event " << ctx.eventNumber
                          << ": no beam spot yet (no AtPerigee TrackState seen and no override "
                             "configured), cannot seed at the perigee; configure Config::beamSpot");
      return ActsExamples::ProcessCode::ABORT;
    }
    seedCfg.beamSpot = m_beamSpot;
  }
  seedCfg.minHits = m_cfg.minHits;
  seedCfg.sigmaD0 = m_cfg.sigmaD0;
  seedCfg.sigmaZ0 = m_cfg.sigmaZ0;
  seedCfg.sigmaPhi = m_cfg.sigmaPhi;
  seedCfg.sigmaTheta = m_cfg.sigmaTheta;
  seedCfg.sigmaRelP = m_cfg.sigmaRelP;
  seedCfg.covInflation = m_cfg.covInflation;
  seedCfg.sigmaTime = m_cfg.sigmaTime;
  seedCfg.hypothesis = Acts::ParticleHypothesis::muon();
  seedCfg.field = m_cfg.field;

  TruthSeedingStats stats;
  auto seeded =
      makeTruthProtoTracks(input, seedCfg, gctx, ctx.magFieldContext,
                            m_cfg.randomSeed + 0x9E3779B97F4A7C15ULL * (ctx.eventNumber + 1),
                            &stats);

  // whiteboard containers: ProtoTrack = measurement indices, one initial parameter set and one
  // origin index per proto track (the stock TrackFittingAlgorithm requires equal counts).
  ActsExamples::ProtoTrackContainer protoTracks;
  protoTracks.reserve(seeded.protoTracks.size());
  for (auto& track : seeded.protoTracks) {
    protoTracks.emplace_back(track.begin(), track.end());
  }
  std::vector<std::int32_t> origins(seeded.origins.begin(), seeded.origins.end());

  m_nEvents += 1;
  m_nProtoTracks += seeded.protoTracks.size();
  m_nInitialParameters += seeded.initialParameters.size();
  if (!seeded.protoTracks.empty()) {
    m_nEventsWithProto += 1;
  }
  m_nSharedMeasurements += stats.nSharedMeasurements;
  m_nBelowMinHits += stats.nBelowMinHits;
  m_nSeedFailures += stats.nSeedFailures;

  m_protoTracks(ctx, std::move(protoTracks));
  m_initialParameters(ctx, std::move(seeded.initialParameters));
  m_protoOrigin(ctx, std::move(origins));
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsProtoTrackCreator::finalize() {
  ACTS_INFO("proto track creator: " << m_nProtoTracks.load() << " proto tracks ("
                                    << m_nInitialParameters.load() << " initial parameter sets) in "
                                    << m_nEvents.load() << " events (" << m_nEventsWithProto.load()
                                    << " with proto tracks), " << m_nSharedMeasurements.load()
                                    << " shared measurements skipped, " << m_nBelowMinHits.load()
                                    << " particles below minHits, " << m_nSeedFailures.load()
                                    << " seed failures, " << m_nBeamSpotMismatches.load()
                                    << " beam-spot mismatches");
  bool ok = true;
  if (m_nProtoTracks.load() != m_nInitialParameters.load()) {
    ACTS_ERROR("proto tracks (" << m_nProtoTracks.load() << ") and initial parameters ("
                                << m_nInitialParameters.load() << ") differ");
    ok = false;
  }
  if (m_cfg.expectedProtoTracks > 0 && m_nProtoTracks.load() != m_cfg.expectedProtoTracks) {
    ACTS_ERROR("expected " << m_cfg.expectedProtoTracks << " proto tracks, got "
                           << m_nProtoTracks.load());
    ok = false;
  }
  if (m_cfg.expectedSharedMeasurements > 0 &&
      m_cfg.expectedSharedMeasurements != m_nSharedMeasurements.load()) {
    ACTS_ERROR("expected " << m_cfg.expectedSharedMeasurements << " shared measurements, got "
                           << m_nSharedMeasurements.load());
    ok = false;
  }
  if (m_nSeedFailures.load() > m_cfg.expectedSeedFailures) {
    ACTS_ERROR("at most " << m_cfg.expectedSeedFailures << " seed failures allowed, got "
                          << m_nSeedFailures.load());
    ok = false;
  }
  if (!ok) {
    return ActsExamples::ProcessCode::ABORT;
  }
  ACTS_INFO("PROTO TRACK CREATOR PASSED");
  return ActsExamples::ProcessCode::SUCCESS;
}

}  // namespace hpsacts
