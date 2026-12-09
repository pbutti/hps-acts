#pragma once
// HPS dipole field map (JeffersonLab/hps-fieldmaps text format) -> ACTS
// InterpolatedBFieldMap, in the HPS tracking frame (default; x_trk = z_det, y_trk = x_det,
// z_trk = y_det, so B ~ -z_trk) or in the detector frame (z ~ beam, y up, B ~ -y_det).
//
// The map-to-detector offsets are applied in the detector frame. The tracking-frame map is the
// same grid with permuted axes and rotated vectors, B_trk(x_trk) = R B_det(R^T x_trk) with
// R = detToTracking(); since R permutes axes, the trilinear interpolation is the same as well.
#include <Acts/MagneticField/BFieldMapUtils.hpp>
#include <Acts/MagneticField/InterpolatedBFieldMap.hpp>

#include "hpsacts/HpsFrame.h"

#include <functional>
#include <memory>
#include <string>

namespace hpsacts {

using HpsFieldMap = decltype(Acts::fieldMapXYZ(
    std::declval<std::function<std::size_t(std::array<std::size_t, 3>, std::array<std::size_t, 3>)>>(),
    {}, {}, {}, {}));

struct FieldMapConfig {
  std::string file;
  /// Map-to-detector offsets from compact.xml <field xoffset/yoffset/zoffset> [mm]
  double xOffset = 21.17;
  double yOffset = 0.0;
  double zOffset = 457.2;
  /// Multiplies the field values (the file already includes the run scaling)
  double scale = 1.0;
  /// Global frame of the returned map
  Frame frame = Frame::Tracking;
};

/// Load the text map. Units in file: positions mm, field in kT ("1000T").
std::shared_ptr<HpsFieldMap> loadFieldMap(const FieldMapConfig& cfg);

}  // namespace hpsacts
