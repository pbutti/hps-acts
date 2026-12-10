#include "hpsacts/algorithms/HpsRefitCheckAlgorithm.h"

#include "hpsacts/HpsTrackParams.h"
#include "hpsacts/HpsTrackStateLocation.h"
#include "hpsacts/HpsTruthProtoTracks.h"

#include <ActsExamples/EventData/IndexSourceLink.hpp>
#include <ActsExamples/Utilities/Range.hpp>
#include <ActsExamples/Framework/WhiteBoard.hpp>

#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>
#include <Acts/EventData/TrackStateType.hpp>
#include <Acts/Geometry/GeometryContext.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <stdexcept>

namespace hpsacts {

namespace {

/// mean and RMS of a sample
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

/// (min, 5%, median, 95%, max) of a sample
std::array<double, 5> quantiles(std::vector<double> v) {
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

std::string quantilesString(const std::vector<double>& v) {
  const auto q = quantiles(v);
  std::ostringstream os;
  os << "[" << q[0] << ", " << q[1] << ", " << q[2] << ", " << q[3] << ", " << q[4] << "]";
  return os.str();
}

const char* const kPullNames[6] = {"d0", "z0", "phi", "theta", "q/p", "t"};

}  // namespace

HpsRefitCheckAlgorithm::HpsRefitCheckAlgorithm(const Config& cfg,
                                               std::unique_ptr<const Acts::Logger> logger)
    : ActsExamples::IAlgorithm("HpsRefitCheckAlgorithm", std::move(logger)), m_cfg(cfg) {
  if (m_cfg.inputTracks.empty()) {
    throw std::invalid_argument("HpsRefitCheckAlgorithm: missing input tracks collection");
  }

  // Handle keys from the constructor (the stock pattern): the Sequencer checks the whiteboard
  // consistency of every element's handles when it is ADDED, before initialize() runs.
  m_tracks.initialize(m_cfg.inputTracks);
  m_protoTracks.initialize(m_cfg.inputProtoTracks);
  m_protoOrigin.initialize(m_cfg.inputProtoOrigin);
  m_particles.initialize(m_cfg.inputParticles);
  m_measurementParticlesMap.initialize(m_cfg.inputMeasurementParticlesMap);
  m_javaTracks.initialize(m_cfg.inputJavaTracks);
}

ActsExamples::ProcessCode HpsRefitCheckAlgorithm::initialize() {
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsRefitCheckAlgorithm::execute(
    const ActsExamples::AlgorithmContext& ctx) const {
  const auto& tracks = m_tracks(ctx);
  const auto& protoTracks = m_protoTracks(ctx);
  const auto& origins = m_protoOrigin(ctx);
  const auto& particles = m_particles(ctx);
  const auto& measurementParticlesMap = m_measurementParticlesMap(ctx);
  const auto& javaTracks = m_javaTracks(ctx);

  m_nEvents += 1;
  m_nProtoTracks += protoTracks.size();
  if (protoTracks.size() != origins.size()) {
    ACTS_ERROR("event " << ctx.eventNumber << ": " << protoTracks.size() << " proto tracks but "
                        << origins.size() << " origin indices");
    return ActsExamples::ProcessCode::ABORT;
  }
  std::size_t nEmpty = 0;
  for (const auto& proto : protoTracks) {
    nEmpty += proto.empty() ? 1 : 0;
  }
  if (nEmpty > 0) {
    ACTS_ERROR("event " << ctx.eventNumber << ": " << nEmpty << " empty proto tracks");
    return ActsExamples::ProcessCode::ABORT;
  }

  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  std::lock_guard<std::mutex> lock(m_statsMutex);

  std::size_t nFitted = 0;
  for (const auto& track : tracks) {
    // measurement indices of the fitted track (its Kalman states)
    std::vector<ActsExamples::Index> indices;
    for (const auto& state : track.trackStatesReversed()) {
      if (!state.typeFlags().isMeasurement() || state.typeFlags().isOutlier()) {
        continue;
      }
      if (state.getUncalibratedSourceLink().template getPtr<ActsExamples::IndexSourceLink>() ==
          nullptr) {
        continue;
      }
      indices.push_back(
          state.getUncalibratedSourceLink().template get<ActsExamples::IndexSourceLink>().index());
    }
    nFitted += 1;

    // majority truth particle of those measurements (truth proto tracks are disjoint, so this is
    // the seed particle)
    std::map<ActsExamples::SimBarcode, std::size_t> counts;
    for (const auto index : indices) {
      for (const auto& [_, barcode] :
           ActsExamples::makeRange(measurementParticlesMap.equal_range(index))) {
        counts[barcode] += 1;
      }
    }
    if (counts.empty()) {
      m_nUnmatchedTracks += 1;
      ACTS_WARNING("event " << ctx.eventNumber << ": fitted track " << track.index()
                            << " has no truth match");
      continue;
    }
    ActsExamples::SimBarcode majority = counts.begin()->first;
    for (const auto& [barcode, count] : counts) {
      if (count > counts.at(majority)) {
        majority = barcode;
      }
    }
    const auto particleIt = particles.find(majority);
    if (particleIt == particles.end()) {
      m_nUnmatchedTracks += 1;
      continue;
    }
    const auto& particle = *particleIt;

    if (!track.hasReferenceSurface()) {
      ACTS_WARNING("event " << ctx.eventNumber << ": fitted track " << track.index()
                            << " has no reference surface: no parameters to check");
      continue;
    }
    const Acts::BoundVector fitted = track.parameters();
    const Acts::BoundMatrix cov = track.covariance();

    // truth reference at the same perigee (exact, unsmeared)
    const TruthSeedParticle truthParticle{particle.position(), particle.momentum(),
                                          particle.charge(), particle.time()};
    std::optional<Acts::BoundTrackParameters> truth;
    try {
      truth = truthParametersAtPerigee(truthParticle, m_cfg.beamSpot, particle.hypothesis(), gctx,
                                       ctx.magFieldContext, m_cfg.field);
    } catch (const std::exception& e) {
      ACTS_WARNING("event " << ctx.eventNumber << ": track " << track.index()
                            << ": no truth reference (" << e.what() << ")");
      continue;
    }

    // pulls and chi2/ndf. ACTS stores nDoF = sum of calibrated sizes (nHits for 1D clusters),
    // not the fit ndf; the fit ndf = nDoF - 5 is the number the hps-java convention reports
    // (Java: ndf = nHits - 5), and the one the plan's "chi2/ndf ~ 1" refers to.
    m_nFittedTracks += 1;
    const int ndf = static_cast<int>(track.nDoF()) - 5;
    const double chi2PerNdf = ndf > 0 ? track.chi2() / static_cast<double>(ndf) : -1.;
    m_ndf.push_back(static_cast<double>(ndf));
    m_chi2PerNdf.push_back(chi2PerNdf);
    double pulls[6] = {0., 0., 0., 0., 0., 0.};
    for (int i = 0; i < 6; ++i) {
      const double sigma = std::sqrt(cov(i, i));
      pulls[i] = sigma > 0. ? (fitted[i] - truth->parameters()[i]) / sigma : 0.;
      m_pulls[i].push_back(pulls[i]);
    }

    // the Java reference: the KalmanFullTracks track(s) matched to the same particle
    for (const auto& javaTrack : javaTracks) {
      if (javaTrack.matchedParticle < 0 ||
          static_cast<std::uint32_t>(javaTrack.matchedParticle) != majority.particle() - 1) {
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
        m_nJavaWithoutPerigee += 1;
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
      // LCIO helix -> ACTS at the same perigee: bz = -bLocal (HPS: B_z < 0), the |B| hps-java
      // used for omega; the charge convention is the tested default (q = sign(omega) * sign(B_z)).
      LcioHelix helix;
      helix.d0 = perigee->params[0];
      helix.phi0 = perigee->params[1];
      helix.omega = perigee->params[2];
      helix.z0 = perigee->params[3];
      helix.tanLambda = perigee->params[4];
      helix.cov = perigee->cov;
      LcioToActsConfig lcioCfg;
      lcioCfg.particleHypothesis = Acts::ParticleHypothesis::muon();
      const auto java = lcioToActs(helix, m_cfg.beamSpot, -perigee->bLocal * Acts::UnitConstants::T,
                                   lcioCfg);
      for (int i = 0; i < 5; ++i) {
        m_javaDiff[i].push_back(fitted[i] - java.parameters()[i]);
      }
      const int javaNdf = javaTrack.ndf;  // Java already stores ndf = nHits - 5
      m_javaChi2PerNdf.push_back(javaNdf > 0 ? javaTrack.chi2 / static_cast<double>(javaNdf) : -1.);
      m_actsChi2PerNdfCompared.push_back(chi2PerNdf);
      for (int i = 0; i < 6; ++i) {
        m_pullsCompared[i].push_back(pulls[i]);
      }
      m_nJavaCompared += 1;
    }
  }
  m_nFitFailures += protoTracks.size() - nFitted;
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsRefitCheckAlgorithm::finalize() {
  const auto [chi2Mean, chi2Rms] = meanRms(m_chi2PerNdf);
  ACTS_INFO("refit check: " << m_nEvents.load() << " events, " << m_nProtoTracks.load()
                           << " proto tracks, " << m_nFittedTracks.load() << " fitted ("
                           << m_nFitFailures.load() << " fit failures), " << m_nUnmatchedTracks.load()
                           << " unmatched, " << m_nJavaCompared.load() << " Java comparisons ("
                           << m_nJavaWithoutPerigee.load() << " Java tracks without AtPerigee)");
  ACTS_INFO("refit check: chi2/ndf mean " << chi2Mean << " rms " << chi2Rms << ", quantiles "
                                          << quantilesString(m_chi2PerNdf)
                                          << " (ndf = nMeasurements - 5, the hps-java convention;"
                                             " ACTS nDoF = nMeasurements)");
  {
    const auto [ndfMean, ndfRms] = meanRms(m_ndf);
    const std::size_t nNoNdf = static_cast<std::size_t>(
        std::count_if(m_ndf.begin(), m_ndf.end(), [](double d) { return d <= 0.; }));
    ACTS_INFO("refit check: ndf mean " << ndfMean << " rms " << ndfRms << ", quantiles "
                                      << quantilesString(m_ndf) << " (" << nNoNdf
                                      << " tracks with ndf <= 0; quantiles are "
                                         "[min, 5%, median, 95%, max])");
  }
  for (int i = 0; i < 6; ++i) {
    const auto [mean, rms] = meanRms(m_pulls[i]);
    ACTS_INFO("refit check: pull " << kPullNames[i] << " (fitted vs truth, perigee at the beam "
                                      "spot): mean " << mean << " rms " << rms);
  }
  for (int i = 0; i < 6; ++i) {
    // the subset with a Java counterpart: the events the muon sample was filtered on
    const auto [mean, rms] = meanRms(m_pullsCompared[i]);
    ACTS_INFO("refit check: pull " << kPullNames[i] << " of the Java-compared tracks (" << m_pullsCompared[i].size()
                                      << "): mean " << mean << " rms " << rms);
  }
  ACTS_INFO("refit check: differences fitted - java (ACTS units, "
            << m_javaChi2PerNdf.size() << " tracks):");
  const char* const names[5] = {"d0 [mm]", "z0 [mm]", "phi [rad]", "theta [rad]", "q/p [1/GeV]"};
  for (int i = 0; i < 5; ++i) {
    const auto [mean, rms] = meanRms(m_javaDiff[i]);
    ACTS_INFO("refit check:   " << names[i] << ": mean " << mean << " rms " << rms << ", quantiles "
                               << quantilesString(m_javaDiff[i]));
  }
  {
    const auto [actsMean, actsRms] = meanRms(m_actsChi2PerNdfCompared);
    const auto [javaMean, javaRms] = meanRms(m_javaChi2PerNdf);
    ACTS_INFO("refit check:   chi2/ndf: ACTS mean " << actsMean << " rms " << actsRms
                                                   << ", Java mean " << javaMean << " rms "
                                                   << javaRms);
  }

  bool ok = true;
  if (m_cfg.expectedFittedTracks > 0 && m_nFittedTracks.load() != m_cfg.expectedFittedTracks) {
    ACTS_ERROR("expected " << m_cfg.expectedFittedTracks << " fitted tracks, got "
                           << m_nFittedTracks.load());
    ok = false;
  }
  if (m_nFitFailures.load() > m_cfg.expectedFitFailures) {
    ACTS_ERROR("at most " << m_cfg.expectedFitFailures << " fit failures allowed, got "
                          << m_nFitFailures.load());
    ok = false;
  }
  if (m_nUnmatchedTracks.load() > m_cfg.expectedUnmatchedTracks) {
    ACTS_ERROR("at most " << m_cfg.expectedUnmatchedTracks << " unmatched fitted tracks allowed, got "
                          << m_nUnmatchedTracks.load());
    ok = false;
  }
  if (!ok) {
    return ActsExamples::ProcessCode::ABORT;
  }
  ACTS_INFO("REFIT CHECK PASSED");
  return ActsExamples::ProcessCode::SUCCESS;
}

}  // namespace hpsacts
