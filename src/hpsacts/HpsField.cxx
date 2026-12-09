#include "hpsacts/HpsField.h"

#include <Acts/Definitions/Units.hpp>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace hpsacts {

std::shared_ptr<HpsFieldMap> loadFieldMap(const FieldMapConfig& cfg) {
  std::ifstream in(cfg.file);
  if (!in) throw std::runtime_error("cannot open field map " + cfg.file);
  std::size_t nx = 0, ny = 0, nz = 0;
  std::string line;
  // first non-blank line holds "nx ny nz"
  while (std::getline(in, line) && line.find_first_not_of(" \t\r") == std::string::npos) {
  }
  std::istringstream(line) >> nx >> ny >> nz;
  if (nx * ny * nz == 0) throw std::runtime_error("bad field map header: " + line);
  // skip column descriptions up to "End of Header"
  while (std::getline(in, line) && line.find("End of Header") == std::string::npos) {
  }
  const std::size_t n = nx * ny * nz;
  std::vector<double> xs, ys, zs;
  std::vector<Acts::Vector3> b;
  xs.reserve(n), ys.reserve(n), zs.reserve(n), b.reserve(n);
  double x, y, z, bx, by, bz;
  const double unit = 1000. * Acts::UnitConstants::T * cfg.scale;  // file is in kT
  while (in >> x >> y >> z >> bx >> by >> bz) {
    xs.push_back(x + cfg.xOffset);
    ys.push_back(y + cfg.yOffset);
    zs.push_back(z + cfg.zOffset);
    b.emplace_back(bx * unit, by * unit, bz * unit);
  }
  if (b.size() != n)
    throw std::runtime_error("field map " + cfg.file + ": expected " + std::to_string(n) +
                             " points, read " + std::to_string(b.size()));
  // file order: x outermost, z fastest
  if (cfg.frame == Frame::Detector) {
    auto l2g = [](std::array<std::size_t, 3> bins, std::array<std::size_t, 3> nb) {
      return bins[0] * (nb[1] * nb[2]) + bins[1] * nb[2] + bins[2];
    };
    // field values already carry units -> BFieldUnit = 1
    return std::make_shared<HpsFieldMap>(Acts::fieldMapXYZ(l2g, xs, ys, zs, b, Acts::UnitConstants::mm, 1.0, false));
  }
  // tracking frame: (x, y, z)_trk = (z, x, y)_det for the grid axes and the field vectors
  const Acts::RotationMatrix3 r = detToTracking();
  for (auto& v : b) v = r * v;
  // bins/nb are (i_trk, j_trk, k_trk) = (iz, ix, iy)_det; file index = ix * (ny nz) + iy * nz + iz
  auto l2g = [](std::array<std::size_t, 3> bins, std::array<std::size_t, 3> nb) {
    const std::size_t ix = bins[1], iy = bins[2], iz = bins[0];
    const std::size_t nyd = nb[2], nzd = nb[0];
    return ix * (nyd * nzd) + iy * nzd + iz;
  };
  return std::make_shared<HpsFieldMap>(Acts::fieldMapXYZ(l2g, zs, xs, ys, b, Acts::UnitConstants::mm, 1.0, false));
}

}  // namespace hpsacts
