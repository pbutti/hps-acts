#include "hpsacts/HpsJavaProtoTracks.h"

#include <Acts/Surfaces/PerigeeSurface.hpp>

#include <algorithm>
#include <cmath>
#include <random>
#include <utility>

namespace hpsacts {

JavaSeedingStats& JavaSeedingStats::operator+=(const JavaSeedingStats& o) {
  nTracks += o.nTracks;
  nProtoTracks += o.nProtoTracks;
  nUnmappedHits += o.nUnmappedHits;
  nUnmappedClusters += o.nUnmappedClusters;
  nBelowMinHits += o.nBelowMinHits;
  nMissingPerigee += o.nMissingPerigee;
  nWithoutBLocal += o.nWithoutBLocal;
  nPivotMismatches += o.nPivotMismatches;
  nSeedFailures += o.nSeedFailures;
  nDuplicateMeasurements += o.nDuplicateMeasurements;
  nMeasurementsUsed += o.nMeasurementsUsed;
  nJavaSeeds += o.nJavaSeeds;
  nTruthSeeds += o.nTruthSeeds;
  return *this;
}

JavaProtoTracks makeJavaProtoTracks(const JavaSeedingInput& input,
                                    const JavaSeedingConfig& config,
                                    const Acts::GeometryContext& gctx,
                                    const Acts::MagneticFieldContext& mctx,
                                    std::uint64_t eventSeed, JavaSeedingStats* stats) {
  JavaSeedingStats local;
  local.nTracks = input.tracks.size();

  const auto perigee = Acts::Surface::makeShared<Acts::PerigeeSurface>(config.beamSpot);
  auto rngOf = [eventSeed](std::size_t trackIndex) {
    // deterministic per (event, java track), the same mixing as the truth source's particles
    std::uint64_t s = eventSeed + 0x9E3779B97F4A7C15ULL * static_cast<std::uint64_t>(trackIndex + 1);
    s ^= s >> 30;  // splitmix64 finalizer
    return s;
  };

  JavaProtoTracks result;
  for (std::size_t ti = 0; ti < input.tracks.size(); ++ti) {
    const JavaSeedTrack& jt = input.tracks[ti];

    // the track's own hit list through the cluster -> measurement map
    std::vector<std::uint32_t> track;
    track.reserve(jt.clusterIndices.size());
    for (const auto& cluster : jt.clusterIndices) {
      if (cluster < 0 || static_cast<std::size_t>(cluster) >= input.clusterToMeasurement.size()) {
        local.nUnmappedHits += 1;  // the reader's -1: the hit is not a strip cluster
        continue;
      }
      const std::int32_t measurement = input.clusterToMeasurement[static_cast<std::size_t>(cluster)];
      if (measurement < 0 ||
          static_cast<std::size_t>(measurement) >= input.measurementBeamX.size()) {
        local.nUnmappedClusters += 1;  // the maker dropped the cluster (or the map is stale)
        continue;
      }
      track.push_back(static_cast<std::uint32_t>(measurement));
    }
    if (track.size() < config.minHits) {
      local.nBelowMinHits += 1;
      continue;
    }

    // count repeated measurement indices (kept: Java's hit list is what it is)
    {
      std::vector<std::uint32_t> sorted = track;
      std::sort(sorted.begin(), sorted.end());
      for (std::size_t i = 1; i < sorted.size(); ++i) {
        if (sorted[i] == sorted[i - 1]) {
          local.nDuplicateMeasurements += 1;
        }
      }
    }

    // sort along the beam coordinate (+x_trk); ties by index, like the truth source
    std::sort(track.begin(), track.end(), [&input](std::uint32_t a, std::uint32_t b) {
      const double xa = input.measurementBeamX.at(a);
      const double xb = input.measurementBeamX.at(b);
      return xa != xb ? xa < xb : a < b;
    });

    // the seed
    std::optional<Acts::BoundTrackParameters> seed;
    if (config.parameters == JavaSeedParameters::Java) {
      if (!jt.perigee.has_value()) {
        local.nMissingPerigee += 1;
        continue;
      }
      if (!(jt.perigee->bLocal > 0.)) {
        local.nWithoutBLocal += 1;  // no lcsim 4.5 float: omega cannot be converted (docs)
        continue;
      }
      const Acts::Vector3 pivot(jt.perigee->referencePoint[0], jt.perigee->referencePoint[1],
                                jt.perigee->referencePoint[2]);
      if ((pivot - config.beamSpot).norm() > std::abs(config.pivotTolerance)) {
        local.nPivotMismatches += 1;
        continue;
      }
      // LCIO helix -> ACTS at the same perigee: bz = -bLocal (HPS: B_z < 0), the |B| hps-java
      // used for omega; the charge convention is the tested default (HpsRefitCheckAlgorithm
      // and HpsFitComparisonWriter convert the same state the same way).
      LcioHelix helix;
      helix.d0 = jt.perigee->params[0];
      helix.phi0 = jt.perigee->params[1];
      helix.omega = jt.perigee->params[2];
      helix.z0 = jt.perigee->params[3];
      helix.tanLambda = jt.perigee->params[4];
      helix.cov = jt.perigee->cov;
      LcioToActsConfig lcioCfg;
      lcioCfg.particleHypothesis = config.hypothesis;
      lcioCfg.timeVariance = config.timeVariance;
      try {
        // lcioToActs builds its own PerigeeSurface at the pivot; rebuild on the shared
        // perigee (the pivot IS the beam spot here), scaling the 5x5 parameter covariance
        // by covInflation^2 (the time variance is left as configured).
        const auto converted =
            lcioToActs(helix, config.beamSpot, -jt.perigee->bLocal * Acts::UnitConstants::T,
                       lcioCfg);
        Acts::BoundVector bound = converted.parameters();
        Acts::BoundMatrix cov =
            converted.covariance().value_or(Acts::BoundMatrix::Zero());
        cov.topLeftCorner<5, 5>() *= config.covInflation * config.covInflation;
        seed.emplace(perigee, bound, cov, config.hypothesis);
      } catch (const std::exception&) {
        local.nSeedFailures += 1;
        continue;
      }
      local.nJavaSeeds += 1;
    } else {
      // truth of the matched particle, smeared exactly like the truth source
      if (jt.matchedParticle < 0 ||
          static_cast<std::size_t>(jt.matchedParticle) >= input.particles.size()) {
        local.nSeedFailures += 1;
        continue;
      }
      const TruthSeedParticle& particle =
          input.particles[static_cast<std::size_t>(jt.matchedParticle)];
      TruthSeedingConfig truthCfg = config.truth;
      truthCfg.beamSpot = config.beamSpot;
      try {
        const auto truth = truthParametersAtPerigee(particle, truthCfg.beamSpot,
                                                    config.hypothesis, gctx, mctx,
                                                    truthCfg.field, truthCfg.planeTolerance);
        std::mt19937_64 rng(rngOf(ti));
        seed.emplace(smearedTruthSeed(truth, truthCfg, perigee, rng));
      } catch (const std::exception&) {
        local.nSeedFailures += 1;
        continue;
      }
      local.nTruthSeeds += 1;
    }

    result.protoTracks.push_back(std::move(track));
    result.initialParameters.push_back(std::move(*seed));
    result.origins.push_back(static_cast<std::uint32_t>(ti));
    local.nProtoTracks += 1;
    local.nMeasurementsUsed += result.protoTracks.back().size();
  }

  if (stats != nullptr) {
    *stats += local;
  }
  return result;
}

}  // namespace hpsacts
