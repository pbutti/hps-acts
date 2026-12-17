#pragma once
// Java proto tracks and initial seed parameters for the HPS refit chain (sequencer plan
// section 3b, Component 4, `java` source; config design 2026-12-12). Framework-free:
// ACTS Core only, like HpsTruthProtoTracks, and library-light: plain-value inputs, no
// ACTS Examples, no LCIO, so the unit tests need neither.
//
// What it does, per event:
//   - one proto track per hps-java KalmanFullTracks track: the track's OWN hit list
//     (clusterIndices) through the cluster -> measurement index map, sorted along the beam
//     coordinate (the same ordering rule as the truth source);
//   - initial BoundTrackParameters per proto track, from ONE OF TWO configurable sources:
//       * `Java`: the track's AtPerigee TrackState, converted with HpsTrackParams
//         (pivot = the Kalman beam spot, bz = -bLocal: hps-java's own |B| for omega), the
//         5x5 parameter covariance scaled by `covInflation`^2 (Java's AtPerigee covariance is
//         its post-fit covariance, usable as a tight or inflated seed);
//       * `TruthSmeared`: the truth parameters of the MATCHED particle (matchedParticle),
//         smeared with exactly the machinery of the truth source (HpsTruthProtoTracks::
//         smearedTruthSeed: same widths, same draw order), so the (java hits, truth seed)
//         vs (truth hits, truth seed) comparison isolates the hit content and the seed A/B
//         within the java source is transport-free: both are at the beam-spot perigee.
//   The start location is the AtPerigee state only (decided 2026-12-12, user: AtFirstHit is
//   not needed - both seed options are natively defined on the beam-spot perigee, and the KF
//   reference surface is the same perigee, so the comparison needs no transport).
//
// Skips (counted in the stats, never silent): hits that are not strip clusters (-1),
// clusters the measurement maker dropped (-1), tracks below minHits after mapping, tracks
// without an AtPerigee state, states with bLocal <= 0 (files without the lcsim 4.5 float),
// pivots that are not the configured beam spot, and seeding failures.
//
// Everything is in ACTS native units and the HPS tracking frame (see HpsTrackParams.h).
#include "hpsacts/HpsTrackParams.h"
#include "hpsacts/HpsTruthProtoTracks.h"

#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/BoundTrackParameters.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <Acts/MagneticField/MagneticFieldProvider.hpp>

#include <array>
#include <cstdint>
#include <optional>
#include <vector>

namespace hpsacts {

/// Where the initial parameters of a java-source proto track come from.
enum class JavaSeedParameters {
  TruthSmeared,  ///< truth of the matched particle, smeared like the truth source
  Java,          ///< the track's own AtPerigee TrackState
};

/// The AtPerigee TrackState of a java track (the seed), reduced to the seeding fields.
struct JavaPerigeeState {
  /// d0 [mm], phi0 [rad], omega [1/mm], z0 [mm], tanLambda.
  std::array<double, 5> params{};
  /// LCIO packed lower triangle (HpsTrackParams.h order).
  std::array<double, 15> cov{};
  /// Pivot / reference point [mm].
  std::array<double, 3> referencePoint{};
  /// |B| [T] hps-java used for omega (lcsim 4.5 extra float).
  double bLocal = 0.;
};

/// One hps-java track, reduced to what the seeding needs (filled by HpsProtoTrackCreator).
struct JavaSeedTrack {
  /// Cluster index per track hit, -1 = the hit is not a strip cluster.
  std::vector<std::int32_t> clusterIndices;
  /// The AtPerigee state, if the track has one (java-parameter seeds).
  std::optional<JavaPerigeeState> perigee;  // the only start location (2026-12-12)
  /// 0-based index of the matched MCParticle, -1 = no match (truth-smeared seeds).
  int matchedParticle = -1;
};

/// Per-event input. `clusterToMeasurement` is the measurement maker's index map (per cluster,
/// -1 = dropped); `measurementBeamX` the beam coordinate of each measurement [mm]; `particles`
/// the same TruthSeedParticle list the truth source uses (index = matchedParticle).
struct JavaSeedingInput {
  std::vector<JavaSeedTrack> tracks;
  std::vector<std::int32_t> clusterToMeasurement;
  std::vector<double> measurementBeamX;
  std::vector<TruthSeedParticle> particles;
};

struct JavaSeedingConfig {
  JavaSeedParameters parameters = JavaSeedParameters::Java;
  /// Minimum number of mapped measurements for a track to become a proto track.
  std::size_t minHits = 6;
  /// Centre of the seeding PerigeeSurface = the Kalman beam spot [mm].
  Acts::Vector3 beamSpot = Acts::Vector3::Zero();
  /// An AtPerigee pivot this far from beamSpot is a mismatch (the track is skipped) [mm].
  double pivotTolerance = 1e-6;
  /// Java-seed 5x5 parameter covariance scale factor (cov * covInflation^2).
  double covInflation = 10.;
  /// Seed time variance of java-parameter seeds [ns^2] (time = 0; LCIO has no time).
  double timeVariance = (1000. * Acts::UnitConstants::ns) * (1000. * Acts::UnitConstants::ns);
  /// Particle hypothesis of the seeds (muon for the HPS refit samples).
  Acts::ParticleHypothesis hypothesis = Acts::ParticleHypothesis::muon();
  /// Settings of the truth-smeared seeds (widths, inflation, time, field); beamSpot and
  /// minHits inside are ignored in favour of this config's fields.
  TruthSeedingConfig truth;
};

struct JavaSeedingStats {
  std::size_t nTracks = 0;                ///< java tracks in the input
  std::size_t nProtoTracks = 0;          ///< tracks that became a proto track
  std::size_t nUnmappedHits = 0;         ///< track hits that are not a strip cluster (-1)
  std::size_t nUnmappedClusters = 0;     ///< hits on a cluster the maker dropped (-1)
  std::size_t nBelowMinHits = 0;         ///< tracks with fewer than minHits mapped measurements
  std::size_t nMissingPerigee = 0;       ///< java-parameter seeds: no AtPerigee state
  std::size_t nWithoutBLocal = 0;        ///< java-parameter seeds: bLocal <= 0 (no lcsim float)
  std::size_t nPivotMismatches = 0;      ///< java-parameter seeds: pivot != beam spot
  std::size_t nSeedFailures = 0;         ///< seeds that could not be built (both sources)
  std::size_t nDuplicateMeasurements = 0;  ///< repeated measurement index within a track
  std::size_t nMeasurementsUsed = 0;    ///< measurement slots written into proto tracks
  std::size_t nJavaSeeds = 0;           ///< proto tracks seeded from the java TrackState
  std::size_t nTruthSeeds = 0;          ///< proto tracks seeded from smeared truth
  JavaSeedingStats& operator+=(const JavaSeedingStats& o);
};

struct JavaProtoTracks {
  /// Measurement indices per proto track, sorted along +beam coordinate.
  std::vector<std::vector<std::uint32_t>> protoTracks;
  /// One per proto track: at PerigeeSurface(config.beamSpot), hypothesis from config.
  std::vector<Acts::BoundTrackParameters> initialParameters;
  /// One per proto track: 0-based java track index (the origin, for bookkeeping).
  std::vector<std::uint32_t> origins;
};

/// Java proto tracks + seeds for one event. Deterministic for a given (input, config,
/// eventSeed). `stats` (optional) receives the per-event counts.
JavaProtoTracks makeJavaProtoTracks(const JavaSeedingInput& input,
                                     const JavaSeedingConfig& config,
                                     const Acts::GeometryContext& gctx,
                                     const Acts::MagneticFieldContext& mctx,
                                     std::uint64_t eventSeed = 0,
                                     JavaSeedingStats* stats = nullptr);

}  // namespace hpsacts
