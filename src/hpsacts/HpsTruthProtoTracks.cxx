#include "hpsacts/HpsTruthProtoTracks.h"

#include "hpsacts/HpsTrackParams.h"

#include <Acts/Surfaces/PerigeeSurface.hpp>
#include <Acts/Surfaces/Surface.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <random>
#include <stdexcept>
#include <unordered_map>

namespace hpsacts {

TruthSeedingStats& TruthSeedingStats::operator+=(const TruthSeedingStats& o) {
  nParticles += o.nParticles;
  nProtoTracks += o.nProtoTracks;
  nBelowMinHits += o.nBelowMinHits;
  nWithoutMeasurements += o.nWithoutMeasurements;
  nSharedMeasurements += o.nSharedMeasurements;
  nMeasurementsUsed += o.nMeasurementsUsed;
  nSeedFailures += o.nSeedFailures;
  return *this;
}

Acts::BoundTrackParameters truthParametersAtPerigee(
    const TruthSeedParticle& particle, const Acts::Vector3& beamSpot,
    const Acts::ParticleHypothesis& hypothesis, const Acts::GeometryContext& gctx,
    const Acts::MagneticFieldContext& mctx,
    const std::shared_ptr<const Acts::MagneticFieldProvider>& field,
    double planeTolerance) {
  const double p = particle.momentum.norm();
  if (!(p > 0.) || particle.charge == 0.) {
    throw std::invalid_argument("truthParametersAtPerigee: particle without momentum or charge");
  }
  const Acts::Vector3 dir = particle.momentum.normalized();
  // The perigee plane: through the beam spot, normal = the transverse part of the direction
  // (LineSurface::referenceFrame col 2). The direct free->bound transform is exact in it.
  const Acts::Vector3 normal = dir - dir.z() * Acts::Vector3::UnitZ();
  if (normal.norm() < 1e-9) {
    throw std::invalid_argument(
        "truthParametersAtPerigee: the direction is (anti)parallel to the perigee axis");
  }
  const double offset = (particle.position - beamSpot).dot(normal.normalized());
  const double qOverP = particle.charge / p;
  Acts::Vector4 pos4;
  pos4 << particle.position, particle.time;

  if (std::abs(offset) <= std::abs(planeTolerance)) {
    auto perigee = Acts::Surface::makeShared<Acts::PerigeeSurface>(beamSpot);
    auto bound =
        Acts::BoundTrackParameters::create(gctx, std::move(perigee), pos4, dir, qOverP,
                                           std::nullopt, hypothesis, std::abs(planeTolerance));
    if (!bound.ok()) {
      throw std::invalid_argument("truthParametersAtPerigee: free->bound transform failed (" +
                                  bound.error().message() + ")");
    }
    return std::move(bound.value());
  }
  if (field == nullptr) {
    throw std::invalid_argument(
        "truthParametersAtPerigee: the vertex is " + std::to_string(offset) +
        " mm off the perigee plane and no magnetic field was given to propagate it");
  }
  // Propagate the truth from the vertex to the perigee (EigenStepper, no navigator: no material).
  auto start = Acts::BoundTrackParameters::createCurvilinear(pos4, dir, qOverP, std::nullopt,
                                                             hypothesis);
  auto propagated = propagateToPerigee(start, beamSpot, field, gctx, mctx);
  if (!propagated.ok()) {
    throw std::invalid_argument("truthParametersAtPerigee: vertex->perigee propagation failed (" +
                                propagated.error().message() + ")");
  }
  return std::move(propagated.value());
}

Acts::BoundTrackParameters smearedTruthSeed(
    const Acts::BoundTrackParameters& truth, const TruthSeedingConfig& config,
    const std::shared_ptr<const Acts::PerigeeSurface>& perigee, std::mt19937_64& rng) {
  // Gaussian smearing of the truth at the perigee (ldmx-sw TruthSeedProcessor pattern)
  auto gauss = [&rng]() { return std::normal_distribution<double>(0., 1.)(rng); };
  Acts::BoundVector bound = truth.parameters();
  bound[Acts::eBoundLoc0] += config.sigmaD0 * gauss();
  bound[Acts::eBoundLoc1] += config.sigmaZ0 * gauss();
  bound[Acts::eBoundPhi] += config.sigmaPhi * gauss();
  bound[Acts::eBoundTheta] += config.sigmaTheta * gauss();
  bound[Acts::eBoundQOverP] *= 1. + config.sigmaRelP * gauss();

  // generous seed covariance, so the refit is never limited by the seed
  const double sdQOverP =
      config.covInflation * config.sigmaRelP * std::abs(bound[Acts::eBoundQOverP]);
  Acts::BoundMatrix cov = Acts::BoundMatrix::Zero();
  cov(Acts::eBoundLoc0, Acts::eBoundLoc0) = std::pow(config.covInflation * config.sigmaD0, 2);
  cov(Acts::eBoundLoc1, Acts::eBoundLoc1) = std::pow(config.covInflation * config.sigmaZ0, 2);
  cov(Acts::eBoundPhi, Acts::eBoundPhi) = std::pow(config.covInflation * config.sigmaPhi, 2);
  cov(Acts::eBoundTheta, Acts::eBoundTheta) =
      std::pow(config.covInflation * config.sigmaTheta, 2);
  cov(Acts::eBoundQOverP, Acts::eBoundQOverP) = sdQOverP * sdQOverP;
  cov(Acts::eBoundTime, Acts::eBoundTime) = config.sigmaTime * config.sigmaTime;

  return Acts::BoundTrackParameters(perigee, bound, cov, config.hypothesis);
}

TruthProtoTracks makeTruthProtoTracks(const TruthSeedingInput& input,
                                      const TruthSeedingConfig& config,
                                      const Acts::GeometryContext& gctx,
                                      const Acts::MagneticFieldContext& mctx,
                                      std::uint64_t eventSeed, TruthSeedingStats* stats) {
  TruthSeedingStats local;
  local.nParticles = input.particles.size();

  // how many (valid) particles contribute to each measurement
  std::unordered_map<std::uint32_t, std::size_t> measurementCount;
  measurementCount.reserve(input.particleMeasurements.size());
  for (const auto& [barcode, index] : input.particleMeasurements) {
    const auto particleIndex = static_cast<std::size_t>(barcode - 1);
    if (barcode == 0 || particleIndex >= input.particles.size() ||
        index >= input.measurementBeamX.size()) {
      continue;  // out of range; the algorithm validates its inputs, this is belt and braces
    }
    measurementCount[index] += 1;
  }
  std::size_t nSharedMeasurements = 0;
  for (const auto& [index, count] : measurementCount) {
    if (count > 1) {
      ++nSharedMeasurements;
    }
  }
  local.nSharedMeasurements = nSharedMeasurements;

  // barcode -> exclusive measurement indices (shared measurements belong to no proto track)
  std::map<std::uint64_t, std::vector<std::uint32_t>> perParticle;
  for (const auto& [barcode, index] : input.particleMeasurements) {
    const auto particleIndex = static_cast<std::size_t>(barcode - 1);
    if (barcode == 0 || particleIndex >= input.particles.size() ||
        index >= input.measurementBeamX.size()) {
      continue;
    }
    if (measurementCount[index] > 1) {
      continue;
    }
    perParticle[barcode].push_back(index);
  }
  local.nWithoutMeasurements = input.particles.size() - perParticle.size();

  auto perigee = Acts::Surface::makeShared<Acts::PerigeeSurface>(config.beamSpot);
  auto rngOf = [eventSeed](std::size_t particleIndex) {
    // deterministic per (event, particle), independent of the processing order
    std::uint64_t s = eventSeed + 0x9E3779B97F4A7C15ULL * static_cast<std::uint64_t>(particleIndex + 1);
    s ^= s >> 30;  // splitmix64 finalizer; enough mixing for seeding
    return s;
  };

  TruthProtoTracks result;
  for (const auto& [barcode, indices] : perParticle) {
    if (indices.size() < config.minHits) {
      local.nBelowMinHits += 1;
      continue;
    }
    const auto particleIndex = static_cast<std::size_t>(barcode - 1);
    const TruthSeedParticle& particle = input.particles[particleIndex];
    std::optional<Acts::BoundTrackParameters> truth;
    try {
      truth = truthParametersAtPerigee(particle, config.beamSpot, config.hypothesis, gctx, mctx,
                                       config.field, config.planeTolerance);
    } catch (const std::exception&) {
      // reason not recorded (framework-free helper); measured on the muon sample: 13 of 18 are
      // "maximum number of steps" and 5 "interpolation out of bounds" - very soft secondaries
      // (p ~ 5-20 MeV) that curl, and hps-acts has no outside-grid field policy yet (open work
      // item of the plan)
      local.nSeedFailures += 1;
      continue;
    }

    // sort along the beam coordinate (+x_trk); ties (two clusters on one sensor) by index
    std::vector<std::uint32_t> track = indices;
    std::sort(track.begin(), track.end(), [&input](std::uint32_t a, std::uint32_t b) {
      const double xa = input.measurementBeamX.at(a);
      const double xb = input.measurementBeamX.at(b);
      return xa != xb ? xa < xb : a < b;
    });

    // Gaussian smearing of the truth at the perigee, on the event's shared perigee surface
    std::mt19937_64 rng(rngOf(particleIndex));
    result.protoTracks.push_back(std::move(track));
    result.initialParameters.push_back(smearedTruthSeed(*truth, config, perigee, rng));
    result.origins.push_back(static_cast<std::uint32_t>(particleIndex));
    local.nProtoTracks += 1;
    local.nMeasurementsUsed += result.protoTracks.back().size();
  }

  if (stats != nullptr) {
    *stats += local;
  }
  return result;
}

}  // namespace hpsacts
