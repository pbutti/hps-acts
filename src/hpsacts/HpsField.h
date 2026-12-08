#pragma once
// HPS dipole field map (JeffersonLab/hps-fieldmaps text format) -> ACTS
// InterpolatedBFieldMap, expressed directly in the HPS *detector* frame
// (z ~ beam, y up, B ~ -y).
#include <Acts/MagneticField/BFieldMapUtils.hpp>
#include <Acts/MagneticField/InterpolatedBFieldMap.hpp>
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
};

/// Load the text map. Units in file: positions mm, field in kT ("1000T").
std::shared_ptr<HpsFieldMap> loadFieldMap(const FieldMapConfig& cfg);

}  // namespace hpsacts
