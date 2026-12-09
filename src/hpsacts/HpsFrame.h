#pragma once
// Global frames used by hps-acts.
//
//  - Detector frame (lcsim / compact.xml, what the hps-java exporter writes): z ~ beam, y up,
//    x in the bend plane, B ~ -y.
//  - HPS tracking frame (hps-java CoordinateTransformations, ldmx-sw TrackingGeometry):
//    x_trk = z_det, y_trk = x_det, z_trk = y_det. The dipole field then points along -z_trk,
//    which is what ACTS's solenoid-style code (seeding, perigee helices) assumes.
//
// The tracking frame is the default for every hps-acts geometry and field. Anything that comes
// from hps-java/LCIO in the detector frame (cluster positions x, covariances C) must be rotated
// with exactly this matrix before it meets an ACTS object:  x -> R x,  C -> R C R^T.
#include <Acts/Definitions/Algebra.hpp>

#include <stdexcept>
#include <string>
#include <string_view>

namespace hpsacts {

enum class Frame { Tracking, Detector };

/// Rotation detector frame -> HPS tracking frame (a pure axis permutation, det = +1):
///   R = [[0,0,1],[1,0,0],[0,1,0]],  x_trk = R x_det.
inline Acts::RotationMatrix3 detToTracking() {
  Acts::RotationMatrix3 r;
  r << 0, 0, 1,  //
      1, 0, 0,   //
      0, 1, 0;
  return r;
}

/// Rotation detector frame -> `frame` (identity for Frame::Detector).
inline Acts::RotationMatrix3 detToFrame(Frame frame) {
  return frame == Frame::Tracking ? detToTracking() : Acts::RotationMatrix3::Identity();
}

/// Index (0, 1, 2 = x, y, z) of the beam axis in `frame`: x in the tracking frame, z in the detector frame.
inline int beamAxisIndex(Frame frame) { return frame == Frame::Tracking ? 0 : 2; }

inline std::string_view frameName(Frame frame) { return frame == Frame::Tracking ? "tracking" : "detector"; }

/// "tracking"/"trk" or "detector"/"det"; throws std::invalid_argument otherwise.
inline Frame parseFrame(std::string_view s) {
  if (s == "tracking" || s == "trk") return Frame::Tracking;
  if (s == "detector" || s == "det") return Frame::Detector;
  throw std::invalid_argument("unknown frame '" + std::string(s) + "' (use tracking|trk or detector|det)");
}

}  // namespace hpsacts
