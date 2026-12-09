#pragma once
// TrackState location codes as written by hps-java (lcsim 4.5, org.lcsim.event.TrackState).
//
// Use these, not the C++ LCIO enum EVENT::TrackState::Location, on hps-java files. The numbers differ from 1 on:
//
//   code   lcsim / hps-java          C++ LCIO (EVENT::TrackState)
//   0      AtOther                   AtOther
//   1      AtPerigee                 AtIP
//   2      AtIP = AtTarget           AtFirstHit
//   3      AtFirstHit                AtLastHit
//   4      AtLastHit                 AtCalorimeter
//   5      AtCalorimeter             AtVertex
//   6      AtVertex                  LastLocation
//
// Source: `javap -constants org.lcsim.event.TrackState` on lcsim-event-model 4.5.0 (the version that writes the
// files), checked 2026-12-09.
//
// What hps-java stores at each location (KalmanInterface.createTrack; measured on the 2021 v10-dev sample):
//   AtOther        one per Kalman site (every sensor on the track's half, with or without a hit; the sites
//                  without a hit are smoothed states without a measurement); pivot = reference point = the
//                  intersection with the sensor plane
//   AtPerigee      pivot = reference point = the Kalman beam spot (steering beamPositionZ, conditions x/y);
//                  first state of the track; the track parameters. Its bLocal is the field at a permuted
//                  point (hps-java bug, KalmanInterface.java:613-621): convert with the stored bLocal anyway
//   AtTarget       pivot = reference point = the intersection with the plane x_trk = beam spot
//   AtFirstHit     at the first hit layer (same convention as AtOther)
//   AtLastHit      at the last hit layer
//   AtCalorimeter  intersection with the ECal face plane
//   AtVertex       not written by the Kalman tracking
#include <optional>
#include <string_view>

namespace hpsacts {

enum class TrackStateLocation : int {
  AtOther = 0,
  AtPerigee = 1,
  AtTarget = 2,
  AtIP = 2,  // lcsim alias of AtTarget
  AtFirstHit = 3,
  AtLastHit = 4,
  AtCalorimeter = 5,
  AtVertex = 6,
};

inline constexpr int toLcio(TrackStateLocation loc) { return static_cast<int>(loc); }

/// The location for an lcsim code read from a file, or nullopt if the code is not an lcsim location.
inline constexpr std::optional<TrackStateLocation> trackStateLocationFromLcio(int code) {
  if (code < 0 || code > 6) return std::nullopt;
  return static_cast<TrackStateLocation>(code);
}

inline constexpr std::string_view name(TrackStateLocation loc) {
  switch (loc) {
    case TrackStateLocation::AtOther: return "AtOther";
    case TrackStateLocation::AtPerigee: return "AtPerigee";
    case TrackStateLocation::AtTarget: return "AtTarget";
    case TrackStateLocation::AtFirstHit: return "AtFirstHit";
    case TrackStateLocation::AtLastHit: return "AtLastHit";
    case TrackStateLocation::AtCalorimeter: return "AtCalorimeter";
    case TrackStateLocation::AtVertex: return "AtVertex";
  }
  return "Unknown";
}

}  // namespace hpsacts
