#pragma once
// The Kalman beam spot of an hps-java recon file (sequencer plan section 3b, Component 4).
//
// The beam spot is not stored anywhere else in the file (checked 2026-12-10: the LCIO run header,
// event parameters and collection parameters carry nothing, the compact/lcdd has no target volume).
// It IS implicit in every AtPerigee TrackState of KalmanFullTracks: its reference point is the
// Kalman beam spot (steering beamPositionZ + conditions x/y), in the tracking frame. On the muon
// sample it is the single constant (-1.1, 0, 0) mm over 1845 tracks / 2001 events.
//
// This is the file-level lookup for the CHAIN: the stock TrackFittingAlgorithm needs its
// referenceSurface (a perigee at the beam spot) before the run starts, while the per-event
// constancy assertion is HpsProtoTrackCreator's job. Framework-free, LCIO only.
#include <Acts/Definitions/Algebra.hpp>

#include <cstddef>
#include <string>

namespace hpsacts {

struct KalmanBeamSpot {
  /// Tracking frame [mm]; meaningful only when `found`.
  Acts::Vector3 position = Acts::Vector3::Zero();
  /// False: the file has no AtPerigee TrackState among the examined tracks.
  bool found = false;
  /// AtPerigee states examined (their reference points all agree within tolerance).
  std::size_t nTracks = 0;
  /// Events read while looking (bounded by maxEvents).
  std::size_t nEvents = 0;
};

/// Read the Kalman beam spot: the reference point of the first AtPerigee (lcsim location code 1)
/// TrackState of the tracks collection, in the tracking frame (hps-java stores TrackState
/// reference points there already; no rotation). Reads at most `maxEvents` events (0: the whole
/// file) and verifies every AtPerigee point it sees against the first, within `tolerance` [mm].
/// Returns found=false when no such state exists. Throws std::runtime_error when the file cannot
/// be opened or the reference points disagree.
KalmanBeamSpot readKalmanBeamSpot(const std::string& input,
                                  const std::string& tracksCollection = "KalmanFullTracks",
                                  std::size_t maxEvents = 0, double tolerance = 1e-6);

}  // namespace hpsacts
