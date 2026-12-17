#include "hpsacts/algorithms/HpsFitComparisonWriter.h"

#include "hpsacts/HpsFrame.h"
#include "hpsacts/HpsMeasurementMapper.h"
#include "hpsacts/HpsSensorLookup.h"
#include "hpsacts/HpsTrackParams.h"
#include "hpsacts/HpsTrackStateLocation.h"
#include "hpsacts/HpsTruthProtoTracks.h"

#include <ActsExamples/EventData/IndexSourceLink.hpp>
#include <ActsExamples/Utilities/Range.hpp>

#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>
#include <Acts/Geometry/GeometryContext.hpp>

#include <TFile.h>
#include <TTree.h>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace hpsacts {

namespace {

/// mean and RMS of a sample (the convention of HpsRefitCheckAlgorithm)
std::pair<double, double> meanRms(const std::vector<double>& v) {
  if (v.empty()) {
    return {0., 0.};
  }
  double sum = 0.;
  for (double x : v) {
    sum += x;
  }
  const double mean = sum / static_cast<double>(v.size());
  double var = 0.;
  for (double x : v) {
    var += (x - mean) * (x - mean);
  }
  return {mean, std::sqrt(var / static_cast<double>(v.size()))};
}

/// (min, 5%, median, 95%, max) of a sample, like HpsRefitCheckAlgorithm::quantiles
std::array<double, 5> quantilesOf(std::vector<double> v) {
  if (v.empty()) {
    return {0., 0., 0., 0., 0.};
  }
  std::sort(v.begin(), v.end());
  auto at = [&](double q) {
    const auto i = static_cast<std::size_t>(q * static_cast<double>(v.size() - 1));
    return v[i];
  };
  return {v.front(), at(0.05), at(0.5), at(0.95), v.back()};
}

/// The fixed-key statistics block of the JSON summary:
/// {mean, rms, median, q05, q95, min, max, n}
nlohmann::json statBlock(std::vector<double> v) {
  const auto [mean, rms] = meanRms(v);
  const auto q = quantilesOf(v);
  return nlohmann::json{
      {"mean", mean}, {"rms", rms},     {"median", q[2]}, {"q05", q[1]},
      {"q95", q[3]},  {"min", q[0]},   {"max", q[4]},    {"n", v.size()},
  };
}

nlohmann::json meanRmsBlock(const std::vector<double>& v) {
  const auto [mean, rms] = meanRms(v);
  return nlohmann::json{{"mean", mean}, {"rms", rms}, {"n", v.size()}};
}

const char* const kPullNames[6] = {"d0", "z0", "phi", "theta", "qOverP", "t"};

/// The per-sensor / per-layer block of cluster-vs-simhit residuals
nlohmann::json residualBlock(const std::vector<double>& u, const std::vector<double>& w) {
  const auto [uMean, uRms] = meanRms(u);
  const auto [wMean, wRms] = meanRms(w);
  return nlohmann::json{
      {"n", u.size()}, {"uMean", uMean}, {"uRms", uRms}, {"wMean", wMean}, {"wRms", wRms}};
}

}  // namespace

// --- the ROOT I/O pimpl --------------------------------------------------------------------------

struct HpsFitComparisonWriter::RootIo {
  TFile file;
  TTree tracksTree{"tracks", "per-fitted-track ACTS/Java/truth comparison at the perigee"};
  TTree hitsTree{"hits", "per-measurement residuals of the fitted tracks"};

  // tracks tree
  std::int32_t tRun = 0, tEvent = 0;
  std::uint32_t tEventIndex = 0;
  std::int32_t tTrackIndex = -1, tJavaTrackIndex = -1, tProtoOrigin = -1;
  std::uint64_t tBarcode = 0, tTrackGlobal = 0;
  std::int32_t tNHits = 0, tNOutliers = 0, tFitStatus = 0;
  std::int32_t tHasTruth = 0, tHasJava = 0;
  double tActsParams[6] = {}, tActsCov[15] = {}, tActsVarTime = 0.;
  double tTruthParams[6] = {};
  double tJavaParams[6] = {}, tJavaCov[15] = {}, tJavaBLocal = 0.;
  double tActsChi2 = 0., tJavaChi2 = 0.;
  std::int32_t tActsNDoF = 0, tActsNdf = 0, tHitsNdf = 0, tJavaNdf = 0;
  double tPullsActs[6] = {}, tPullsJava[5] = {};

  // hits tree
  std::uint64_t hTrackGlobal = 0;
  std::int32_t hRun = 0, hEvent = 0, hTrackIndex = -1;
  std::uint32_t hMeasurementIndex = 0;
  std::int32_t hClusterIndex = -1;
  std::int64_t hSensorId = 0;
  std::int32_t hLayer = 0, hModuleLayer = 0, hAxial = 0, hTop = 0;
  double hU = 0., hVarU = 0., hV = 0., hW = 0.;
  double hUFitted = 0., hVarFitted = 0., hResActs = 0., hPullActs = 0.;
  std::int32_t hHasJavaState = 0;
  double hUJava = 0., hResJava = 0.;
  std::int32_t hNSimHits = 0, hSimHitIndex = -1;
  double hUSim = 0., hWSim = 0., hResUSim = 0., hResWSim = 0.;

  explicit RootIo(const std::string& path) : file(path.c_str(), "RECREATE") {
    if (!file.IsOpen()) {
      throw std::runtime_error("HpsFitComparisonWriter: cannot create " + path);
    }
    tracksTree.Branch("run", &tRun, "run/I");
    tracksTree.Branch("event", &tEvent, "event/I");
    tracksTree.Branch("eventIndex", &tEventIndex, "eventIndex/i");
    tracksTree.Branch("trackIndex", &tTrackIndex, "trackIndex/I");
    tracksTree.Branch("trackGlobal", &tTrackGlobal, "trackGlobal/L");
    tracksTree.Branch("javaTrackIndex", &tJavaTrackIndex, "javaTrackIndex/I");
    tracksTree.Branch("protoOrigin", &tProtoOrigin, "protoOrigin/I");
    tracksTree.Branch("barcode", &tBarcode, "barcode/L");
    tracksTree.Branch("nHits", &tNHits, "nHits/I");
    tracksTree.Branch("nOutliers", &tNOutliers, "nOutliers/I");
    tracksTree.Branch("fitStatus", &tFitStatus, "fitStatus/I");
    tracksTree.Branch("hasTruth", &tHasTruth, "hasTruth/I");
    tracksTree.Branch("hasJava", &tHasJava, "hasJava/I");
    tracksTree.Branch("actsParams", tActsParams, "actsParams[6]/D");
    tracksTree.Branch("actsCov", tActsCov, "actsCov[15]/D");
    tracksTree.Branch("actsVarTime", &tActsVarTime, "actsVarTime/D");
    tracksTree.Branch("truthParams", tTruthParams, "truthParams[6]/D");
    tracksTree.Branch("javaParams", tJavaParams, "javaParams[6]/D");
    tracksTree.Branch("javaCov", tJavaCov, "javaCov[15]/D");
    tracksTree.Branch("javaBLocal", &tJavaBLocal, "javaBLocal/D");
    tracksTree.Branch("actsChi2", &tActsChi2, "actsChi2/D");
    tracksTree.Branch("actsNDoF", &tActsNDoF, "actsNDoF/I");
    tracksTree.Branch("actsNdf", &tActsNdf, "actsNdf/I");      ///< ACTS convention: nDoF - 5
    tracksTree.Branch("hitsNdf", &tHitsNdf, "hitsNdf/I");      ///< hps-java convention: nHits - 5
    tracksTree.Branch("javaChi2", &tJavaChi2, "javaChi2/D");
    tracksTree.Branch("javaNdf", &tJavaNdf, "javaNdf/I");
    tracksTree.Branch("pullsActs", tPullsActs, "pullsActs[6]/D");
    tracksTree.Branch("pullsJava", tPullsJava, "pullsJava[5]/D");

    hitsTree.Branch("trackGlobal", &hTrackGlobal, "trackGlobal/l");
    hitsTree.Branch("run", &hRun, "run/I");
    hitsTree.Branch("event", &hEvent, "event/I");
    hitsTree.Branch("trackIndex", &hTrackIndex, "trackIndex/I");
    hitsTree.Branch("measurementIndex", &hMeasurementIndex, "measurementIndex/i");
    hitsTree.Branch("clusterIndex", &hClusterIndex, "clusterIndex/I");
    hitsTree.Branch("sensorId", &hSensorId, "sensorId/l");
    hitsTree.Branch("layer", &hLayer, "layer/I");
    hitsTree.Branch("moduleLayer", &hModuleLayer, "moduleLayer/I");
    hitsTree.Branch("axial", &hAxial, "axial/I");
    hitsTree.Branch("top", &hTop, "top/I");
    hitsTree.Branch("u", &hU, "u/D");
    hitsTree.Branch("varU", &hVarU, "varU/D");
    hitsTree.Branch("v", &hV, "v/D");
    hitsTree.Branch("w", &hW, "w/D");
    hitsTree.Branch("uFitted", &hUFitted, "uFitted/D");
    hitsTree.Branch("varFitted", &hVarFitted, "varFitted/D");
    hitsTree.Branch("resActs", &hResActs, "resActs/D");
    hitsTree.Branch("pullActs", &hPullActs, "pullActs/D");
    hitsTree.Branch("hasJavaState", &hHasJavaState, "hasJavaState/I");
    hitsTree.Branch("uJava", &hUJava, "uJava/D");
    hitsTree.Branch("resJava", &hResJava, "resJava/D");
    hitsTree.Branch("nSimHits", &hNSimHits, "nSimHits/I");
    hitsTree.Branch("simHitIndex", &hSimHitIndex, "simHitIndex/I");
    hitsTree.Branch("uSim", &hUSim, "uSim/D");
    hitsTree.Branch("wSim", &hWSim, "wSim/D");
    hitsTree.Branch("resUSim", &hResUSim, "resUSim/D");
    hitsTree.Branch("resWSim", &hResWSim, "resWSim/D");
  }
};

// --- the algorithm -------------------------------------------------------------------------------

HpsFitComparisonWriter::HpsFitComparisonWriter(const Config& cfg,
                                               std::unique_ptr<const Acts::Logger> logger)
    : ActsExamples::IAlgorithm("HpsFitComparisonWriter", std::move(logger)), m_cfg(cfg) {
  if (m_cfg.geometry == nullptr) {
    throw std::invalid_argument(
        "HpsFitComparisonWriter: no tracking geometry given (Config::geometry)");
  }
  if (m_cfg.inputTracks.empty()) {
    throw std::invalid_argument("HpsFitComparisonWriter: missing input tracks collection");
  }
  // Handle keys from the constructor (the stock pattern): the Sequencer checks the whiteboard
  // consistency of every element's handles when it is ADDED, before initialize() runs.
  m_tracks.initialize(m_cfg.inputTracks);
  m_protoTracks.initialize(m_cfg.inputProtoTracks);
  m_protoOrigin.initialize(m_cfg.inputProtoOrigin);
  m_particles.initialize(m_cfg.inputParticles);
  m_measurementParticlesMap.initialize(m_cfg.inputMeasurementParticlesMap);
  m_javaTracks.initialize(m_cfg.inputJavaTracks);
  m_clusters.initialize(m_cfg.inputClusters);
  m_clusterTruth.initialize(m_cfg.inputClusterTruth);
  m_clusterToMeasurement.initialize(m_cfg.inputClusterToMeasurement);
  m_simHits.initialize(m_cfg.inputSimHits);
  m_eventInfo.initialize(m_cfg.inputEventInfo);
}

HpsFitComparisonWriter::~HpsFitComparisonWriter() = default;

std::string HpsFitComparisonWriter::summaryPath() const {
  if (!m_cfg.summaryPath.empty()) {
    return m_cfg.summaryPath;
  }
  std::string path = m_cfg.filePath;
  if (path.ends_with(".root")) {
    path.resize(path.size() - 5);
  }
  return path + ".json";
}

ActsExamples::ProcessCode HpsFitComparisonWriter::initialize() {
  try {
    if (const auto parent = std::filesystem::path(m_cfg.filePath).parent_path();
        !parent.empty()) {
      std::filesystem::create_directories(parent);
    }
    m_root = std::make_unique<RootIo>(m_cfg.filePath);
  } catch (const std::exception& e) {
    ACTS_ERROR("cannot open " << m_cfg.filePath << ": " << e.what());
    return ActsExamples::ProcessCode::ABORT;
  }
  // The mapper of HpsMeasurementMaker: same lookup + frame, so the local u of a cluster here is
  // the measurement the fit saw. Flags are not interesting (the sim-hit w residual is a result,
  // not a quality failure); only unknown sensors count.
  HpsMeasurementMapper::Config mapperCfg;
  m_mapper = std::make_unique<HpsMeasurementMapper>(
      mapperCfg, std::make_shared<SensorLookup>(SensorLookup::fromTrackingGeometry(*m_cfg.geometry)));
  ACTS_INFO("writing monitoring trees to " << m_cfg.filePath << ", JSON summary to "
                                           << summaryPath());
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsFitComparisonWriter::execute(
    const ActsExamples::AlgorithmContext& ctx) const {
  const auto& tracks = m_tracks(ctx);
  const auto& protoTracks = m_protoTracks(ctx);
  const auto& particles = m_particles(ctx);
  const auto& measurementParticlesMap = m_measurementParticlesMap(ctx);
  const auto& javaTracks = m_javaTracks(ctx);
  const auto& clusters = m_clusters(ctx);
  const auto& clusterTruth = m_clusterTruth(ctx);
  const auto& clusterToMeasurement = m_clusterToMeasurement(ctx);
  const auto& simHits = m_simHits(ctx);
  const auto& info = m_eventInfo(ctx);

  m_nEvents += 1;
  m_nProtoTracks += protoTracks.size();

  // measurement index -> cluster index (the maker wrote the inverse; -1 = dropped)
  std::vector<std::int32_t> measurementToCluster;
  std::int32_t maxMeasurement = -1;
  for (std::size_t c = 0; c < clusterToMeasurement.size(); ++c) {
    maxMeasurement = std::max(maxMeasurement, clusterToMeasurement[c]);
  }
  measurementToCluster.assign(static_cast<std::size_t>(maxMeasurement) + 1, -1);
  for (std::size_t c = 0; c < clusterToMeasurement.size(); ++c) {
    if (clusterToMeasurement[c] >= 0) {
      measurementToCluster.at(static_cast<std::size_t>(clusterToMeasurement[c])) =
          static_cast<std::int32_t>(c);
    }
  }

  // No alignment: the HPS geometry context is nominal.
  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();

  // Map a DETECTOR-frame position onto a sensor of the cluster `cluster` (given by its cellId):
  // local (u, v, w) on that sensor's surface. nullopt for an unknown sensor.
  const auto mapOntoSensor = [&](const StripCluster& cluster,
                                 const Acts::Vector3& posDet)
      -> std::optional<MappedMeasurement> {
    StripCluster point = cluster;  // the sensor comes from the cluster's cellId
    point.globalPos = posDet;
    point.globalCov = Acts::SquareMatrix3::Zero();
    point.nStrips = 0;
    const auto mapped = m_mapper->map(point, gctx);
    if ((mapped.flags & kFlagUnknownSensor) != 0) {
      return std::nullopt;
    }
    return mapped;
  };

  std::lock_guard<std::mutex> lock(m_mutex);
  auto& io = *m_root;

  std::size_t nFitted = 0;
  for (const auto& track : tracks) {
    // measurement indices of the fitted track (its Kalman states), like HpsRefitCheckAlgorithm
    struct HitState {
      std::size_t index;        ///< measurement index
      std::uint64_t geoId;      ///< measurement geometry id
      double uFitted;           ///< smoothed loc0 [mm]
      double varFitted;         ///< smoothed loc0 variance [mm^2]
    };
    std::vector<HitState> hitStates;
    std::size_t nOutliers = 0;
    for (const auto& state : track.trackStatesReversed()) {
      if (!state.typeFlags().isMeasurement()) {
        if (state.typeFlags().isOutlier()) {
          ++nOutliers;
        }
        continue;
      }
      if (state.getUncalibratedSourceLink().template getPtr<ActsExamples::IndexSourceLink>() ==
          nullptr) {
        continue;
      }
      const auto& link =
          state.getUncalibratedSourceLink().template get<ActsExamples::IndexSourceLink>();
      // the fitted state at the measurement: smoothed (the fit runs with smoothing)
      const bool smoothed = state.hasSmoothed();
      const auto& params = smoothed ? state.smoothed() : state.filtered();
      const auto& cov = smoothed ? state.smoothedCovariance() : state.filteredCovariance();
      hitStates.push_back({link.index(), link.geometryId().value(),
                           params[Acts::eBoundLoc0], cov(Acts::eBoundLoc0, Acts::eBoundLoc0)});
    }
    nFitted += 1;

    // bookkeeping columns
    io.tRun = info.runNumber;
    io.tEvent = info.eventNumber;
    io.tEventIndex = static_cast<std::uint32_t>(ctx.eventNumber);
    io.tTrackIndex = static_cast<std::int32_t>(track.index());
    io.tTrackGlobal = 0;  // set below, once the track is counted
    io.tNHits = static_cast<std::int32_t>(hitStates.size());
    io.tNOutliers = static_cast<std::int32_t>(nOutliers);
    io.tFitStatus = track.hasReferenceSurface() ? 0 : 1;  // 0 = fitted with a reference surface
    if (!track.hasReferenceSurface()) {
      m_nNoReferenceSurface += 1;
    }
    io.tJavaTrackIndex = -1;
    io.tProtoOrigin = -1;
    io.tBarcode = 0;
    io.tHasTruth = 0;
    io.tHasJava = 0;
    std::fill(std::begin(io.tActsParams), std::end(io.tActsParams), 0.);
    std::fill(std::begin(io.tActsCov), std::end(io.tActsCov), 0.);
    io.tActsVarTime = 0.;
    std::fill(std::begin(io.tTruthParams), std::end(io.tTruthParams), 0.);
    std::fill(std::begin(io.tJavaParams), std::end(io.tJavaParams), 0.);
    std::fill(std::begin(io.tJavaCov), std::end(io.tJavaCov), 0.);
    io.tJavaBLocal = 0.;
    io.tActsChi2 = track.chi2();
    io.tActsNDoF = static_cast<std::int32_t>(track.nDoF());
    io.tActsNdf = static_cast<std::int32_t>(track.nDoF()) - 5;
    io.tHitsNdf = static_cast<std::int32_t>(hitStates.size()) - 5;
    io.tJavaChi2 = 0.;
    io.tJavaNdf = 0;
    std::fill(std::begin(io.tPullsActs), std::end(io.tPullsActs), 0.);
    std::fill(std::begin(io.tPullsJava), std::end(io.tPullsJava), 0.);

    // majority truth particle of those measurements (truth proto tracks are disjoint, so this is
    // the seed particle) - HpsRefitCheckAlgorithm's rule
    std::map<ActsExamples::SimBarcode, std::size_t> counts;
    for (const auto& hit : hitStates) {
      for (const auto& [_, barcode] :
           ActsExamples::makeRange(measurementParticlesMap.equal_range(hit.index))) {
        counts[barcode] += 1;
      }
    }
    const auto& particle = [&]() -> std::optional<ActsExamples::SimParticle> {
      if (counts.empty()) {
        return std::nullopt;
      }
      ActsExamples::SimBarcode majority = counts.begin()->first;
      for (const auto& [barcode, count] : counts) {
        if (count > counts.at(majority)) {
          majority = barcode;
        }
      }
      const auto particleIt = particles.find(majority);
      if (particleIt == particles.end()) {
        return std::nullopt;
      }
      io.tBarcode = majority.particle();
      io.tProtoOrigin = static_cast<std::int32_t>(majority.particle() - 1);
      return *particleIt;
    }();

    // fitted parameters + covariance at the perigee (the fitter's reference surface)
    if (track.hasReferenceSurface()) {
      const Acts::BoundVector fitted = track.parameters();
      const Acts::BoundMatrix cov = track.covariance();
      for (int i = 0; i < 6; ++i) {
        io.tActsParams[i] = fitted[i];
      }
      // 5x5 parameter block in LCIO lower-triangle packing (the time variance is separate)
      int k = 0;
      for (int r = 0; r < 5; ++r) {
        for (int c = 0; c <= r; ++c) {
          io.tActsCov[k++] = cov(r, c);
        }
      }
      io.tActsVarTime = cov(Acts::eBoundTime, Acts::eBoundTime);
    } else {
      ACTS_WARNING("event " << ctx.eventNumber << ": fitted track " << track.index()
                            << " has no reference surface: no parameters written");
    }

    // exact truth at the same perigee + pulls
    if (particle.has_value() && track.hasReferenceSurface()) {
      const TruthSeedParticle truthParticle{particle->position(), particle->momentum(),
                                            particle->charge(), particle->time()};
      try {
        const auto truth = truthParametersAtPerigee(truthParticle, m_cfg.beamSpot,
                                                   particle->hypothesis(), gctx,
                                                   ctx.magFieldContext, m_cfg.field);
        io.tHasTruth = 1;
        for (int i = 0; i < 6; ++i) {
          io.tTruthParams[i] = truth.parameters()[i];
        }
        const Acts::BoundMatrix cov = track.covariance();
        for (int i = 0; i < 6; ++i) {
          const double sigma = std::sqrt(cov(i, i));
          io.tPullsActs[i] = sigma > 0. ? (io.tActsParams[i] - io.tTruthParams[i]) / sigma : 0.;
          m_pullsActs[i].push_back(io.tPullsActs[i]);
        }
      } catch (const std::exception& e) {
        ACTS_WARNING("event " << ctx.eventNumber << ": track " << track.index()
                              << ": no truth reference (" << e.what() << ")");
      }
    } else if (!particle.has_value()) {
      m_nUnmatchedTracks += 1;
      ACTS_WARNING("event " << ctx.eventNumber << ": fitted track " << track.index()
                            << " has no truth match");
    }

    // the Java reference: the first KalmanFullTracks track matched to the same particle
    // (HpsRefitCheckAlgorithm compares every match; the tree keeps one per fitted track)
    std::optional<Acts::BoundTrackParameters> java;
    if (particle.has_value() && io.tBarcode > 0) {
      for (std::size_t j = 0; j < javaTracks.size(); ++j) {
        const auto& javaTrack = javaTracks[j];
        if (javaTrack.matchedParticle < 0 ||
            static_cast<std::uint32_t>(javaTrack.matchedParticle) != io.tBarcode - 1) {
          continue;
        }
        const JavaTrackState* perigee = nullptr;
        for (const auto& state : javaTrack.states) {
          if (state.location == toLcio(TrackStateLocation::AtPerigee)) {
            perigee = &state;
            break;
          }
        }
        if (perigee == nullptr) {
          continue;
        }
        const Acts::Vector3 pivot(perigee->referencePoint[0], perigee->referencePoint[1],
                                  perigee->referencePoint[2]);
        if ((pivot - m_cfg.beamSpot).norm() > 1e-6) {
          ACTS_WARNING("event " << ctx.eventNumber << ": Java AtPerigee reference point ("
                                << pivot.transpose()
                                << ") is not the configured beam spot; comparison skipped");
          continue;
        }
        LcioHelix helix;
        helix.d0 = perigee->params[0];
        helix.phi0 = perigee->params[1];
        helix.omega = perigee->params[2];
        helix.z0 = perigee->params[3];
        helix.tanLambda = perigee->params[4];
        helix.cov = perigee->cov;
        LcioToActsConfig lcioCfg;
        lcioCfg.particleHypothesis = Acts::ParticleHypothesis::muon();
        try {
          java = lcioToActs(helix, m_cfg.beamSpot, -perigee->bLocal * Acts::UnitConstants::T,
                            lcioCfg);
        } catch (const std::exception& e) {
          ACTS_WARNING("event " << ctx.eventNumber << ": Java track " << j
                                << " does not convert (" << e.what() << ")");
          continue;
        }
        io.tJavaTrackIndex = static_cast<std::int32_t>(j);
        io.tHasJava = 1;
        io.tJavaBLocal = perigee->bLocal;
        io.tJavaChi2 = javaTrack.chi2;
        io.tJavaNdf = javaTrack.ndf;  // Java stores ndf = nHits - 5
        break;
      }
    }

    const double chi2PerNdfActs = io.tActsNdf > 0 ? io.tActsChi2 / io.tActsNdf : -1.;
    const double chi2PerNdfHits = io.tHitsNdf > 0 ? io.tActsChi2 / io.tHitsNdf : -1.;
    m_chi2PerNdfActs.push_back(chi2PerNdfActs);
    m_chi2PerNdfHits.push_back(chi2PerNdfHits);

    if (java.has_value() && track.hasReferenceSurface()) {
      const Acts::BoundMatrix javaCov = java->covariance().value_or(Acts::BoundMatrix::Zero());
      for (int i = 0; i < 6; ++i) {
        io.tJavaParams[i] = java->parameters()[i];
      }
      int k = 0;
      for (int r = 0; r < 5; ++r) {
        for (int c = 0; c <= r; ++c) {
          io.tJavaCov[k++] = javaCov(r, c);
        }
      }
      for (int i = 0; i < 5; ++i) {
        m_javaDiff[i].push_back(io.tActsParams[i] - io.tJavaParams[i]);
        const double sigma = std::sqrt(javaCov(i, i));
        if (io.tHasTruth != 0 && sigma > 0.) {
          io.tPullsJava[i] = (io.tJavaParams[i] - io.tTruthParams[i]) / sigma;
          m_pullsJava[i].push_back(io.tPullsJava[i]);
        }
      }
      const double javaChi2PerNdf = io.tJavaNdf > 0 ? io.tJavaChi2 / io.tJavaNdf : -1.;
      m_chi2PerNdfJava.push_back(javaChi2PerNdf);
      m_chi2PerNdfActsCompared.push_back(chi2PerNdfActs);
      m_nJavaCompared += 1;
      // hit-content invariance: the fitted ACTS track must carry exactly the Java track's hits
      // (ndf = nHits - 5) on java-source chains; on truth-source chains the difference is the
      // hits Java's own fit dropped (counted per track, not per hit)
      if (io.tNHits != io.tJavaNdf + 5) {
        m_nHitsMismatchJava += 1;
      }
    }

    m_nFittedTracks += 1;
    io.tTrackGlobal = m_nFittedTracks.load();
    io.tracksTree.Fill();

    // --- one row per measurement of this fitted track -------------------------------------------
    for (const auto& hit : hitStates) {
      if (hit.index >= measurementToCluster.size() ||
          measurementToCluster.at(hit.index) < 0) {
        ACTS_WARNING("event " << ctx.eventNumber << ": track " << track.index()
                              << ": measurement " << hit.index
                              << " has no cluster on the whiteboard; row skipped");
        continue;
      }
      const std::size_t clusterIndex = static_cast<std::size_t>(measurementToCluster.at(hit.index));
      const StripCluster& cluster = clusters.at(clusterIndex);
      // the cluster WITH its covariance: loc0/varLoc0 are the measurement the fit saw (the maker
      // uses the same mapper + geometry), and w is the off-plane check value
      const auto mapped = m_mapper->map(cluster, gctx);
      if ((mapped.flags & kFlagUnknownSensor) != 0) {
        ACTS_WARNING("event " << ctx.eventNumber << ": cluster " << clusterIndex
                              << " has no sensor in the geometry; row skipped");
        continue;
      }
      const auto* element = m_cfg.geometry->findByGeometryId(hit.geoId);
      if (element == nullptr) {
        ACTS_WARNING("event " << ctx.eventNumber << ": geometry id " << hit.geoId
                              << " is not a sensor of the geometry; row skipped");
        continue;
      }

      io.hTrackGlobal = io.tTrackGlobal;
      io.hRun = io.tRun;
      io.hEvent = io.tEvent;
      io.hTrackIndex = io.tTrackIndex;
      io.hMeasurementIndex = static_cast<std::uint32_t>(hit.index);
      io.hClusterIndex = static_cast<std::int32_t>(clusterIndex);
      io.hSensorId = element->spec().sensorId;
      io.hLayer = element->spec().layer;
      io.hModuleLayer = element->spec().moduleLayer();
      io.hAxial = element->spec().axial ? 1 : 0;
      io.hTop = element->spec().top ? 1 : 0;
      io.hU = mapped.loc0;       // == the measurement the fit saw (same mapper + geometry)
      io.hVarU = mapped.varLoc0;
      io.hV = mapped.loc1;
      io.hW = mapped.w;
      io.hUFitted = hit.uFitted;
      io.hVarFitted = hit.varFitted;
      io.hResActs = io.hU - io.hUFitted;  // measurement - fitted state
      const double var = io.hVarU - io.hVarFitted;  // the KF's residual covariance (V - H C H^T)
      if (var > 0.) {
        io.hPullActs = io.hResActs / std::sqrt(var);
      } else {
        io.hPullActs = 0.;
        m_nBadPulls += 1;
      }

      // the Java track state on this sensor (a per-site state: AtOther / AtFirstHit / AtLastHit;
      // the reference point of such a state IS its intersection with the sensor plane, so its
      // local u is the u of the reference point; tracking frame -> det frame for the mapper)
      io.hHasJavaState = 0;
      io.hUJava = 0.;
      io.hResJava = 0.;
      if (io.tJavaTrackIndex >= 0) {
        const auto& javaTrack = javaTracks.at(static_cast<std::size_t>(io.tJavaTrackIndex));
        const Acts::RotationMatrix3 trackingToDet = m_mapper->detToGlobal().transpose();
        std::optional<MappedMeasurement> best;
        for (const auto& state : javaTrack.states) {
          const auto loc = trackStateLocationFromLcio(state.location);
          if (!loc.has_value() || (*loc != TrackStateLocation::AtOther &&
                                    *loc != TrackStateLocation::AtFirstHit &&
                                    *loc != TrackStateLocation::AtLastHit)) {
            continue;
          }
          const Acts::Vector3 ref(state.referencePoint[0], state.referencePoint[1],
                                  state.referencePoint[2]);
          auto onSensor = mapOntoSensor(cluster, trackingToDet * ref);
          if (!onSensor.has_value() ||
              std::abs(onSensor->w) > m_cfg.javaStatePlaneTolerance) {
            continue;
          }
          if (!best.has_value() || std::abs(onSensor->w) < std::abs(best->w)) {
            best = std::move(onSensor);
          }
        }
        if (best.has_value()) {
          io.hHasJavaState = 1;
          io.hUJava = best->loc0;
          io.hResJava = io.hU - io.hUJava;
          m_nHitsWithJavaState += 1;
        }
      }

      // cluster-vs-simhit: the matched sim hit closest in u on this sensor
      io.hNSimHits = 0;
      io.hSimHitIndex = -1;
      io.hUSim = 0.;
      io.hWSim = 0.;
      io.hResUSim = 0.;
      io.hResWSim = 0.;
      const auto& truth = clusterTruth.at(clusterIndex);
      io.hNSimHits = static_cast<std::int32_t>(truth.simHits.size());
      std::optional<MappedMeasurement> bestSim;
      std::int32_t bestSimIndex = -1;
      for (const auto simIndex : truth.simHits) {
        if (simIndex >= simHits.size()) {
          continue;
        }
        auto onSensor = mapOntoSensor(cluster, simHits.at(simIndex).position);
        if (!onSensor.has_value()) {
          continue;
        }
        if (!bestSim.has_value() ||
            std::abs(io.hU - onSensor->loc0) < std::abs(io.hU - bestSim->loc0)) {
          bestSimIndex = static_cast<std::int32_t>(simIndex);
          bestSim = std::move(onSensor);
        }
      }
      if (bestSimIndex >= 0) {
        io.hSimHitIndex = bestSimIndex;
        io.hUSim = bestSim->loc0;
        io.hWSim = bestSim->w;
        io.hResUSim = io.hU - io.hUSim;  // cluster minus simhit, sensor frame
        io.hResWSim = io.hW - io.hWSim;
        m_nHitsWithSimHit += 1;
        m_simResU[io.hSensorId].push_back(io.hResUSim);
        m_simResW[io.hSensorId].push_back(io.hResWSim);
        m_simResUByLayer[io.hLayer].push_back(io.hResUSim);
        m_simResWByLayer[io.hLayer].push_back(io.hResWSim);
        m_sensorLayers.emplace(io.hSensorId,
                               std::make_pair(element->spec().layer, element->spec().moduleLayer()));
      }

      io.hitsTree.Fill();
      m_nHits += 1;
    }
  }
  m_nFitFailures += protoTracks.size() - nFitted;
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsFitComparisonWriter::finalize() {
  // --- JSON summary ---------------------------------------------------------------------------
  nlohmann::json summary;
  summary["nEvents"] = m_nEvents.load();
  summary["nProtoTracks"] = m_nProtoTracks.load();
  summary["nFittedTracks"] = m_nFittedTracks.load();
  summary["nFitFailures"] = m_nFitFailures.load();
  summary["nUnmatchedTracks"] = m_nUnmatchedTracks.load();
  summary["nTracksWithoutReferenceSurface"] = m_nNoReferenceSurface.load();
  summary["nJavaCompared"] = m_nJavaCompared.load();
  summary["nHits"] = m_nHits.load();
  summary["nHitsWithJavaState"] = m_nHitsWithJavaState.load();
  summary["nHitsWithSimHit"] = m_nHitsWithSimHit.load();
  summary["nBadPulls"] = m_nBadPulls.load();
  summary["nHitsMismatchJava"] = m_nHitsMismatchJava.load();

  for (int i = 0; i < 6; ++i) {
    summary["pullsActsVsTruth"][kPullNames[i]] = statBlock(m_pullsActs[i]);
  }
  const char* const kJavaNames[5] = {"d0", "z0", "phi", "theta", "qOverP"};
  for (int i = 0; i < 5; ++i) {
    summary["pullsJavaVsTruth"][kJavaNames[i]] = statBlock(m_pullsJava[i]);
  }
  summary["chi2PerNdf"]["acts"] = statBlock(m_chi2PerNdfActs);
  summary["chi2PerNdf"]["actsNdfConvention"] = "nDoF - 5";
  summary["chi2PerNdf"]["actsHitsConvention"] = statBlock(m_chi2PerNdfHits);
  summary["chi2PerNdf"]["actsHitsConventionNdf"] = "nHits - 5 (the hps-java convention)";
  summary["chi2PerNdf"]["java"] = statBlock(m_chi2PerNdfJava);
  summary["chi2PerNdf"]["actsOfJavaCompared"] = statBlock(m_chi2PerNdfActsCompared);
  for (int i = 0; i < 5; ++i) {
    summary["actsVsJava"][kJavaNames[i]] = meanRmsBlock(m_javaDiff[i]);
  }
  for (const auto& [sensorId, _] : m_simResU) {
    summary["clusterVsSimhit"]["perSensor"][std::to_string(sensorId)] = residualBlock(
        m_simResU[sensorId], m_simResW[sensorId]);
    const auto [layer, moduleLayer] = m_sensorLayers.at(sensorId);
    summary["clusterVsSimhit"]["perSensor"][std::to_string(sensorId)]["layer"] = layer;
    summary["clusterVsSimhit"]["perSensor"][std::to_string(sensorId)]["moduleLayer"] = moduleLayer;
  }
  for (const auto& [layer, res] : m_simResUByLayer) {
    summary["clusterVsSimhit"]["perLayer"][std::to_string(layer)] =
        residualBlock(res, m_simResWByLayer[layer]);
  }

  // --- printed summary (the same numbers) ------------------------------------------------------
  ACTS_INFO("fit comparison: " << m_nEvents.load() << " events, " << m_nProtoTracks.load()
                               << " proto tracks, " << m_nFittedTracks.load() << " fitted ("
                               << m_nFitFailures.load() << " fit failures), "
                               << m_nUnmatchedTracks.load() << " unmatched, "
                               << m_nJavaCompared.load() << " Java comparisons, "
                               << m_nHits.load() << " hit rows (" << m_nHitsWithJavaState.load()
                               << " with a Java state, " << m_nHitsWithSimHit.load()
                               << " with a sim hit, " << m_nBadPulls.load() << " bad pulls)");
  {
    const auto block = summary["chi2PerNdf"]["acts"];
    ACTS_INFO("fit comparison: chi2/ndf (nDoF - 5): mean " << block["mean"].get<double>()
                                                          << " rms " << block["rms"].get<double>()
                                                          << ", median "
                                                          << block["median"].get<double>()
                                                          << ", [q05, q95] = ["
                                                          << block["q05"].get<double>() << ", "
                                                          << block["q95"].get<double>() << "]");
  }
  for (int i = 0; i < 6; ++i) {
    const auto& block = summary["pullsActsVsTruth"][kPullNames[i]];
    ACTS_INFO("fit comparison: pull " << kPullNames[i] << " (ACTS vs truth): mean "
                                      << block["mean"].get<double>() << " rms "
                                      << block["rms"].get<double>());
  }
  for (int i = 0; i < 5; ++i) {
    const auto& block = summary["pullsJavaVsTruth"][kJavaNames[i]];
    ACTS_INFO("fit comparison: pull " << kJavaNames[i] << " (Java vs truth): mean "
                                      << block["mean"].get<double>() << " rms "
                                      << block["rms"].get<double>());
  }
  for (int i = 0; i < 5; ++i) {
    const auto& block = summary["actsVsJava"][kJavaNames[i]];
    ACTS_INFO("fit comparison: fitted - java " << kJavaNames[i] << ": mean "
                                               << block["mean"].get<double>() << " rms "
                                               << block["rms"].get<double>());
  }

  // --- write the files ------------------------------------------------------------------------
  if (m_root != nullptr) {
    m_root->file.cd();
    m_root->tracksTree.Write();
    m_root->hitsTree.Write();
    m_root->file.Close();
  }
  const std::string path = summaryPath();
  try {
    if (const auto parent = std::filesystem::path(path).parent_path(); !parent.empty()) {
      std::filesystem::create_directories(parent);
    }
    std::ofstream out(path);
    out << summary.dump(2) << '\n';
    if (!out.good()) {
      throw std::runtime_error("write failed");
    }
  } catch (const std::exception& e) {
    ACTS_ERROR("cannot write the JSON summary to " << path << ": " << e.what());
    return ActsExamples::ProcessCode::ABORT;
  }
  ACTS_INFO("FIT COMPARISON WRITTEN: " << m_cfg.filePath << " + " << path);
  return ActsExamples::ProcessCode::SUCCESS;
}

}  // namespace hpsacts
