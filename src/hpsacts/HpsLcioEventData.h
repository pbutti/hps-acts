#pragma once
// Decoded hps-java LCIO event data: the plain containers HpsLcioReader puts on the ACTS Examples
// whiteboard (framework-free types, no LCIO includes, so consumers need no LCIO).
//
// Frame conventions (main plan section 4, sequencer plan section 3b):
//   - StripCluster positions/covariances stay in the DETECTOR frame, exactly as LCIO stores them.
//     The rotation into the ACTS global (HPS tracking) frame happens in HpsMeasurementMaker,
//     which needs the geometry; see HpsFrame.h.
//   - JavaTrack parameters, covariances and reference points are already in the HPS tracking
//     frame (hps-java KalmanInterface LCIO convention: d0, phi0, omega [1/mm], z0, tanLambda).
//   - JavaTrackState::location uses the LCSIM numbering, not the C++ LCIO one:
//     see HpsTrackStateLocation.h.
//
// Index conventions: `particles` (the SimParticleContainer the reader also writes) is indexed
// 0..n-1 in MCParticle collection order; JavaTrack::matchedParticle and ClusterTruth::particles
// use those indices. ClusterTruth::simHits indexes the SimTrackerHit collection.
#include "hpsacts/HpsMeasurementMapper.h"

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace hpsacts {

/// One TrackState of an hps-java Track (LCIO record, tracking frame).
struct JavaTrackState {
  /// lcsim location code (HpsTrackStateLocation.h); -1 if LCIO gave none.
  int location = -1;
  /// d0 [mm], phi0 [rad], omega [1/mm], z0 [mm], tanLambda [-], in the tracking frame.
  std::array<double, 5> params{};
  /// LCIO packed lower triangle, row-wise: (0,0), (1,0), (1,1), (2,0), ... (4,4).
  std::array<double, 15> cov{};
  /// Pivot/reference point [mm], tracking frame.
  std::array<double, 3> referencePoint{};
  /// |B| [T] that hps-java used for omega (the lcsim 4.5 extra float; needs the patched LCIO).
  /// 0 for files written without it (LCIO 2.16 conversions): use with care (docs/hps-java_bugs.md).
  double bLocal = 0.0;
};

/// One hps-java KalmanFullTracks track (plus its truth match), decoded per event.
struct JavaTrack {
  /// Position of each getTrackerHits() hit in `hps_clusters`; -1 if it is not a strip cluster.
  std::vector<int> clusterIndices;
  std::vector<JavaTrackState> states;
  double chi2 = 0.0;
  int ndf = 0;
  /// Index of the matched MCParticle in `particles` (KalmanFullTracksToMCParticleRelations);
  /// -1 if the track has no match.
  int matchedParticle = -1;
};

/// Truth of one strip cluster: cluster -> raw hits -> SVTTrueHitRelations -> SimTrackerHits
/// -> MCParticles (raw-hit-to-simhit relation, MANY_TO_MANY in hps-java; entries deduplicated).
struct ClusterTruth {
  std::vector<std::uint32_t> particles;  // indices into `particles` (MCParticle)
  std::vector<std::uint32_t> simHits;    // indices into the SimTrackerHit collection
};

/// One SimTrackerHit of the LCIO "TrackerHits" collection, as far as the monitoring needs it
/// (HpsFitComparisonWriter's cluster-vs-simhit residuals). The position is the DETECTOR frame,
/// exactly as LCIO stores it; mapping to a sensor surface is the consumer's job (HpsMeasurementMaker
/// pattern: the reader does no geometry).
struct SimHitInfo {
  Acts::Vector3 position = Acts::Vector3::Zero();  ///< [mm], detector frame
  double time = 0.;                                 ///< [ns]
};

/// One entry per SimTrackerHit, in LCIO collection order (ClusterTruth::simHits indexes it).
using SimHitContainer = std::vector<SimHitInfo>;

/// Run/event bookkeeping of one read event.
struct HpsEventInfo {
  std::int32_t runNumber = 0;
  /// LCIO event number (negative in hps-java files; NOT the Sequencer event number).
  std::int32_t eventNumber = 0;
  std::string detectorName;
};

using JavaTrackContainer = std::vector<JavaTrack>;
/// One entry per strip cluster, in cluster order.
using ClusterTruthContainer = std::vector<ClusterTruth>;
using ClusterContainer = std::vector<StripCluster>;

}  // namespace hpsacts
