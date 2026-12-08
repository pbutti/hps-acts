// Load an HPS field map into ACTS and compare interpolated values with raw
// grid nodes (exact at nodes), plus print B along the beam axis.
// Usage: field_check map.dat [samples.txt]
//   samples.txt: "x y z Bx By Bz" (mm, T) from SvtGeometryExportDriver (lcsim FieldMap.getField)
#include "hpsacts/HpsField.h"
#include <Acts/Definitions/Units.hpp>
#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

using namespace Acts::UnitLiterals;

int main(int argc, char** argv) {
  if (argc < 2) { std::cerr << "usage: field_check map.dat\n"; return 1; }
  hpsacts::FieldMapConfig cfg;
  cfg.file = argv[1];
  auto map = hpsacts::loadFieldMap(cfg);
  Acts::MagneticFieldContext mctx;
  auto cache = map->makeCache(mctx);

  // 1) compare at every 997th grid node of the raw file
  std::ifstream in(cfg.file);
  std::string line;
  while (std::getline(in, line) && line.find("End of Header") == std::string::npos) {}
  double x, y, z, bx, by, bz, maxd = 0;
  long i = 0, nchk = 0, nout = 0;
  while (in >> x >> y >> z >> bx >> by >> bz) {
    if (i++ % 997) continue;
    Acts::Vector3 pos(x + cfg.xOffset, y + cfg.yOffset, z + cfg.zOffset);
    auto r = map->getField(pos, cache);
    if (!r.ok()) { ++nout; continue; }  // upper grid edge is outside the half-open grid
    Acts::Vector3 ref(bx, by, bz);
    ref *= 1000_T;
    maxd = std::max(maxd, (*r - ref).norm());
    ++nchk;
  }
  std::cout << "node check: " << nchk << " nodes, max |dB| = " << maxd / 1_T << " T"
            << " (" << nout << " on the upper edge, skipped)\n";

  // 2) B along the beam line in the detector frame
  std::cout << "z_det[mm]   Bx[T]      By[T]      Bz[T]\n";
  for (double zd : {-500., 0., 100., 300., 457.2, 600., 900., 1400.}) {
    auto r = map->getField(Acts::Vector3(0, 0, zd), cache);
    if (!r.ok()) { std::cout << zd << "  outside\n"; continue; }
    std::printf("%8.1f  %9.5f  %9.5f  %9.5f\n", zd, (*r)[0] / 1_T, (*r)[1] / 1_T, (*r)[2] / 1_T);
  }
  // 3) compare with lcsim field samples
  double maxs = 0, maxrel = 0;
  long ns = 0, nso = 0;
  if (argc > 2) {
    std::ifstream sf(argv[2]);
    std::string l;
    while (std::getline(sf, l)) {
      if (l.empty() || l[0] == '#') continue;
      std::istringstream is(l);
      is >> x >> y >> z >> bx >> by >> bz;
      auto r = map->getField(Acts::Vector3(x, y, z), cache);
      if (!r.ok()) { ++nso; continue; }
      Acts::Vector3 ref(bx, by, bz);
      double d = (*r / 1_T - ref).norm();
      maxs = std::max(maxs, d);
      if (ref.norm() > 0.1) maxrel = std::max(maxrel, d / ref.norm());
      ++ns;
    }
    std::cout << "lcsim samples: " << ns << " compared (" << nso << " outside map), max |dB| = " << maxs
              << " T, max rel. diff (|B|>0.1 T) = " << maxrel << "\n";
  }
  return (maxd < 1e-9 * 1_T && maxs < 1e-4) ? 0 : 2;
}
