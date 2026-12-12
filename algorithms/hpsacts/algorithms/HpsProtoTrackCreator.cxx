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
  m_clusterToMeasurement.initialize(m_cfg.inputClusterToMeasurement);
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
            << (m_cfg.beamSpotFromFile ? "from the first AtPerigee state" : "from config")
            << (m_cfg.source == ProtoTrackSource::Java
                    ? std::format(", initial parameters {}, Java covariance inflation {}",
                                  m_cfg.initialParameters == JavaSeedParameters::TruthSmeared
                                      ? "truth-smeared"
                                      : "java TrackState",
                                  m_cfg.javaCovInflation)
                    : std::format(", smearing sigmas d0 {:.2f} z0 {:.2f} phi {:.2e} theta "
                                  "{:.2e} relP {:.2e}",
                                  m_cfg.sigmaD0, m_cfg.sigmaZ0, m_cfg.sigmaPhi, m_cfg.sigmaTheta,
                                  m_cfg.sigmaRelP)));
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

  // Particles and the beam coordinate of every measurement (its sensor centre): shared by
  // both sources (the truth mode seeds the particles, the java mode the matched particle of
  // each track; both sort along the beam coordinate).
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

  const std::uint64_t eventSeed =
      m_cfg.randomSeed + 0x9E3779B97F4A7C15ULL * (ctx.eventNumber + 1);

  // whiteboard containers: ProtoTrack = measurement indices, one initial parameter set and one
  // origin index per proto track (the stock TrackFittingAlgorithm requires equal counts).
  ActsExamples::ProtoTrackContainer protoTracks;
  ActsExamples::TrackParametersContainer initialParameters;
  std::vector<std::int32_t> origins;
  std::size_t nProtoTracks = 0;
  std::size_t nBelowMinHits = 0;
  std::size_t nSeedFailures = 0;
  std::size_t nSharedMeasurements = 0;

  if (m_cfg.source == ProtoTrackSource::Truth) {
    TruthSeedingStats stats;
    auto seeded = makeTruthProtoTracks(input, seedCfg, gctx, ctx.magFieldContext, eventSeed,
                                       &stats);
    protoTracks.reserve(seeded.protoTracks.size());
    for (auto& track : seeded.protoTracks) {
      protoTracks.emplace_back(track.begin(), track.end());
    }
    initialParameters = std::move(seeded.initialParameters);
    origins.assign(seeded.origins.begin(), seeded.origins.end());
    nProtoTracks = stats.nProtoTracks;
    nBelowMinHits = stats.nBelowMinHits;
    nSeedFailures = stats.nSeedFailures;
    nSharedMeasurements = stats.nSharedMeasurements;
  } else {
    // JavaSeedingInput: the tracks with their AtPerigee state and matched particle, the
    // cluster -> measurement map, the beam coordinates and the particles (truth-smeared seeds)
    JavaSeedingInput jinput;
    jinput.tracks.reserve(javaTracks.size());
    for (const auto& javaTrack : javaTracks) {
      JavaSeedTrack seedTrack;
      seedTrack.clusterIndices = javaTrack.clusterIndices;
      seedTrack.matchedParticle = javaTrack.matchedParticle;
      for (const auto& state : javaTrack.states) {
        if (state.location != toLcio(TrackStateLocation::AtPerigee)) {
          continue;
        }
        seedTrack.perigee = JavaPerigeeState{state.params, state.cov, state.referencePoint,
                                            state.bLocal};
        break;
      }
      jinput.tracks.push_back(std::move(seedTrack));
    }
    jinput.clusterToMeasurement = m_clusterToMeasurement(ctx);
    jinput.measurementBeamX = input.measurementBeamX;
    jinput.particles = input.particles;

    JavaSeedingConfig jcfg;
    jcfg.parameters = m_cfg.initialParameters;
    jcfg.minHits = m_cfg.minHits;
    jcfg.beamSpot = seedCfg.beamSpot;
    jcfg.covInflation = m_cfg.javaCovInflation;
    jcfg.hypothesis = seedCfg.hypothesis;
    jcfg.truth = seedCfg;

    JavaSeedingStats stats;
    auto seeded = makeJavaProtoTracks(jinput, jcfg, gctx, ctx.magFieldContext, eventSeed,
                                       &stats);
    protoTracks.reserve(seeded.protoTracks.size());
    for (auto& track : seeded.protoTracks) {
      protoTracks.emplace_back(track.begin(), track.end());
    }
    initialParameters = std::move(seeded.initialParameters);
    origins.assign(seeded.origins.begin(), seeded.origins.end());
    nProtoTracks = stats.nProtoTracks;
    nBelowMinHits = stats.nBelowMinHits;
    nSeedFailures = stats.nSeedFailures;
    m_nUnmappedHits += stats.nUnmappedHits;
    m_nUnmappedClusters += stats.nUnmappedClusters;
    m_nMissingPerigee += stats.nMissingPerigee;
    m_nWithoutBLocal += stats.nWithoutBLocal;
    m_nPivotMismatches += stats.nPivotMismatches;
    m_nDuplicateMeasurements += stats.nDuplicateMeasurements;
    m_nJavaSeeds += stats.nJavaSeeds;
    m_nTruthSeeds += stats.nTruthSeeds;
  }

  m_nEvents += 1;
  m_nProtoTracks += nProtoTracks;
  m_nInitialParameters += initialParameters.size();
  if (!protoTracks.empty()) {
    m_nEventsWithProto += 1;
  }
  m_nSharedMeasurements += nSharedMeasurements;
  m_nBelowMinHits += nBelowMinHits;
  m_nSeedFailures += nSeedFailures;

  m_protoTracks(ctx, std::move(protoTracks));
  m_initialParameters(ctx, std::move(initialParameters));
  m_protoOrigin(ctx, std::move(origins));
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsProtoTrackCreator::finalize() {
  if (m_cfg.source == ProtoTrackSource::Java) {
    ACTS_INFO("proto track creator: " << m_nProtoTracks.load() << " java proto tracks in "
                                      << m_nEvents.load() << " events (" << m_nJavaSeeds.load()
                                      << " TrackState seeds, " << m_nTruthSeeds.load()
                                      << " truth-smeared seeds), " << m_nUnmappedHits.load()
                                      << " hits not on a cluster, " << m_nUnmappedClusters.load()
                                      << " hits on a dropped cluster, " << m_nBelowMinHits.load()
                                      << " tracks below minHits, " << m_nMissingPerigee.load()
                                      << " without AtPerigee state, " << m_nWithoutBLocal.load()
                                      << " without bLocal, " << m_nPivotMismatches.load()
                                      << " pivot mismatches, " << m_nSeedFailures.load()
                                      << " seed failures, " << m_nDuplicateMeasurements.load()
                                      << " duplicate measurements, " << m_nBeamSpotMismatches.load()
                                      << " beam-spot mismatches");
  } else {
    ACTS_INFO("proto track creator: " << m_nProtoTracks.load() << " proto tracks ("
                                      << m_nInitialParameters.load() << " initial parameter sets) in "
                                      << m_nEvents.load() << " events (" << m_nEventsWithProto.load()
                                      << " with proto tracks), " << m_nSharedMeasurements.load()
                                      << " shared measurements skipped, " << m_nBelowMinHits.load()
                                      << " particles below minHits, " << m_nSeedFailures.load()
                                      << " seed failures, " << m_nBeamSpotMismatches.load()
                                      << " beam-spot mismatches");
  }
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
