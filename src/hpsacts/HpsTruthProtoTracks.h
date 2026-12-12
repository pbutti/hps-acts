#pragma once
// Truth proto tracks and truth-smeared seed parameters for the HPS refit chain (sequencer plan
// section 3b, Component 4, `truth` source). Framework-free: ACTS Core only (the same rules as
// HpsTrackParams), so the later JNA front-end and the unit tests need no ACTS Examples.
//
// What it does, per event:
//   - one proto track per truth particle with at least `minHits` measurements, from the
//     particle-measurements map (measurement indices, sorted along the beam coordinate +x_trk;
//     measurements shared by more than one particle are skipped and counted, measurements without
//     truth never appear in any map entry and so in no proto track);
//   - one set of initial BoundTrackParameters per proto track: the exact truth parameters at a
//     PerigeeSurface centred on the beam spot, Gaussian-smeared per parameter, with a generous
//     seed covariance (ldmx-sw TruthSeedProcessor pattern: sigma * inflation, defaults such that
//     the refit is never limited by the seed);
//   - the origin index (0-based particle index; barcode - 1 in the reader convention) per proto
//     track, for bookkeeping and the truth/Java comparison.
//
// Everything is in ACTS native units and the HPS tracking frame (the frame of the geometry, field
// and measurements): positions mm, momenta GeV, angles rad, q/p in e/GeV, B in native units
// (e.g. -0.85 * Acts::UnitConstants::T).
//
// Truth at the perigee: the particle vertex equals the beam spot in the current samples, but that
// is not assumed. Within `planeTolerance` of the perigee plane (through the beam spot, normal =
// transverse direction) the direct free->bound transform is exact; a vertex further along the
// track is propagated to the perigee with the EigenStepper in `field` (HpsTrackParams::
// propagateToPerigee, no navigator, no material). No field and an off-plane vertex is an error.
#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Definitions/TrackParametrization.hpp>
#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/BoundTrackParameters.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <Acts/MagneticField/MagneticFieldProvider.hpp>
#include <Acts/Utilities/Result.hpp>

#include <cstdint>
#include <memory>
#include <optional>
#include <random>
#include <utility>
#include <vector>

namespace Acts {
class PerigeeSurface;
}  // namespace Acts

namespace hpsacts {

/// One truth particle, the minimum truth seeding needs (tracking frame, ACTS native units).
/// Charge in units of e (LCIO / SimParticle convention, -1 for the mu- of the samples).
struct TruthSeedParticle {
  Acts::Vector3 position = Acts::Vector3::Zero();  ///< vertex / global position [mm]
  Acts::Vector3 momentum = Acts::Vector3::Zero(); ///< [GeV]
  double charge = 0.;                              ///< in e
  double time = 0.;                                ///< [ns]
};

/// Per-event input. Particle index i has barcode i + 1 (the reader's convention:
/// barcode = MCParticle collection index + 1); `particleMeasurements` carries that barcode.
struct TruthSeedingInput {
  std::vector<TruthSeedParticle> particles;
  /// (barcode = particle index + 1, measurement index); any order, duplicates allowed.
  std::vector<std::pair<std::uint64_t, std::uint32_t>> particleMeasurements;
  /// Beam coordinate (x_trk) of each measurement [mm], for sorting the proto tracks.
  std::vector<double> measurementBeamX;
};

struct TruthSeedingConfig {
  /// Minimum number of measurements for a particle to become a proto track.
  std::size_t minHits = 6;
  /// Centre of the seeding PerigeeSurface, the Kalman beam spot (tracking frame [mm]).
  Acts::Vector3 beamSpot = Acts::Vector3::Zero();
  /// Vertex offset along the flight direction (transverse part) up to which the direct
  /// free->bound transform is used [mm]; beyond it the vertex is propagated in `field`.
  double planeTolerance = 1e-4;
  /// Gaussian smearing widths; 0 = do not smear that parameter (exact truth seed).
  double sigmaD0 = 0.5;     ///< [mm]
  double sigmaZ0 = 0.5;     ///< [mm]
  double sigmaPhi = 5e-3;   ///< [rad]
  double sigmaTheta = 5e-3;  ///< [rad]
  double sigmaRelP = 0.05;  ///< fractional: q/p smeared by (1 + sigmaRelP * g)
  /// Seed covariance diagonal: (covInflation * sigma)^2 per parameter, and
  /// (covInflation * sigmaRelP * |q/p|)^2 for q/p (ldmx-sw TruthSeedProcessor pattern).
  double covInflation = 10.;
  /// Seed time standard deviation [ns] (time is not measured; large, like LcioToActsConfig).
  double sigmaTime = 1000.;
  /// Particle hypothesis of the seeds (muon for the HPS refit samples).
  Acts::ParticleHypothesis hypothesis = Acts::ParticleHypothesis::muon();
  /// Field for the vertex -> perigee propagation (only needed for off-plane vertices).
  std::shared_ptr<const Acts::MagneticFieldProvider> field;
};

struct TruthSeedingStats {
  std::size_t nParticles = 0;             ///< particles in the input
  std::size_t nProtoTracks = 0;           ///< particles with >= minHits exclusive measurements
  std::size_t nBelowMinHits = 0;          ///< particles with measurements but < minHits
  std::size_t nWithoutMeasurements = 0;   ///< particles with no measurement at all
  std::size_t nSharedMeasurements = 0;    ///< skipped: belonging to more than one particle
  std::size_t nMeasurementsUsed = 0;      ///< measurement slots written into proto tracks
  std::size_t nSeedFailures = 0;           ///< particles lost: no truth parameters at the perigee
  TruthSeedingStats& operator+=(const TruthSeedingStats& o);
};

struct TruthProtoTracks {
  /// Measurement indices per proto track, sorted along +beam coordinate.
  std::vector<std::vector<std::uint32_t>> protoTracks;
  /// One per proto track: at PerigeeSurface(config.beamSpot), particle hypothesis from config.
  std::vector<Acts::BoundTrackParameters> initialParameters;
  /// One per proto track: 0-based particle index (barcode - 1).
  std::vector<std::uint32_t> origins;
};

/// Exact truth parameters of a particle at PerigeeSurface(beamSpot), no smearing, no covariance.
/// Also the truth reference of the pull computation (HpsRefitCheckAlgorithm). `field` is only used
/// for a vertex off the perigee plane (see TruthSeedingConfig::planeTolerance).
/// Throws std::invalid_argument for a particle without momentum/charge, a direction along the
/// perigee axis, or an off-plane vertex that cannot be propagated.
Acts::BoundTrackParameters truthParametersAtPerigee(
    const TruthSeedParticle& particle, const Acts::Vector3& beamSpot,
    const Acts::ParticleHypothesis& hypothesis, const Acts::GeometryContext& gctx,
    const Acts::MagneticFieldContext& mctx,
    const std::shared_ptr<const Acts::MagneticFieldProvider>& field = nullptr,
    double planeTolerance = 1e-4);

/// Gaussian-smeared seed parameters + seed covariance from exact truth parameters at
/// PerigeeSurface(beamSpot) (the ldmx-sw TruthSeedProcessor pattern). The five draws happen
/// in the fixed order d0, z0, phi, theta, q/p on `rng`, on the shared `perigee` surface.
/// makeTruthProtoTracks (truth source) and makeJavaProtoTracks (java source, TruthSmeared
/// seeds) both call this, so the two sources smear identically.
Acts::BoundTrackParameters smearedTruthSeed(
    const Acts::BoundTrackParameters& truth, const TruthSeedingConfig& config,
    const std::shared_ptr<const Acts::PerigeeSurface>& perigee, std::mt19937_64& rng);

/// Proto tracks + smeared truth seeds for one event. Deterministic for a given (input, config,
/// eventSeed). `stats` (optional) receives the per-event counts.
TruthProtoTracks makeTruthProtoTracks(const TruthSeedingInput& input,
                                      const TruthSeedingConfig& config,
                                      const Acts::GeometryContext& gctx,
                                      const Acts::MagneticFieldContext& mctx,
                                      std::uint64_t eventSeed = 0,
                                      TruthSeedingStats* stats = nullptr);

}  // namespace hpsacts
