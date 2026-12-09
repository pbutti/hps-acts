// Load an HPS field map into ACTS in the detector and in the tracking frame and check:
//  1. detector frame: interpolated values equal the raw grid nodes (every 997th node);
//  2. tracking frame: B_trk(R x) = R B_det(x) at random points inside the map, with R an
//     independent copy of x_trk = z_det, y_trk = x_det, z_trk = y_det;
//  3. tracking frame: B_z ~ -0.85 T on the plateau (z_det = x_trk = 300..600 mm on the beam line),
//     B_x, B_y small there;
//  4. optional: lcsim field samples (detector frame) agree in the detector frame, and in the
//     tracking frame after rotating positions and vectors.
// Exit code 0 = all checks passed, 77 = map file missing (CTest SKIP_RETURN_CODE), else failure.
//
// usage: field_check map.dat [samples.txt]
//   samples.txt: "x y z Bx By Bz" (mm, T) from SvtGeometryExportDriver (lcsim FieldMap.getField)
#include "hpsacts/HpsField.h"

#include <Acts/Definitions/Units.hpp>
#include <Acts/MagneticField/MagneticFieldContext.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

using namespace Acts::UnitLiterals;

namespace {
int nFail = 0;
void check(bool ok, const std::string& what) {
  if (!ok) {
    ++nFail;
    std::cout << "FAIL: " << what << "\n";
  }
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: field_check map.dat [samples.txt]\n";
    return 1;
  }
  if (!std::filesystem::exists(argv[1])) {
    std::cout << "field map " << argv[1] << " not found: SKIPPED\n";
    return 77;
  }
  hpsacts::FieldMapConfig cfgDet, cfgTrk;
  cfgDet.file = cfgTrk.file = argv[1];
  cfgDet.frame = hpsacts::Frame::Detector;
  cfgTrk.frame = hpsacts::Frame::Tracking;
  auto mapDet = hpsacts::loadFieldMap(cfgDet);
  auto mapTrk = hpsacts::loadFieldMap(cfgTrk);
  Acts::MagneticFieldContext mctx;
  auto cacheDet = mapDet->makeCache(mctx);
  auto cacheTrk = mapTrk->makeCache(mctx);
  Acts::RotationMatrix3 R = Acts::RotationMatrix3::Zero();
  R(0, 2) = R(1, 0) = R(2, 1) = 1;  // x_trk = z_det, y_trk = x_det, z_trk = y_det

  // 1) compare at every 997th grid node of the raw file (detector frame; tracking frame rotated)
  std::ifstream in(argv[1]);
  std::string line;
  while (std::getline(in, line) && line.find("End of Header") == std::string::npos) {
  }
  double x, y, z, bx, by, bz, maxd = 0, maxdT = 0;
  long i = 0, nchk = 0, nout = 0;
  while (in >> x >> y >> z >> bx >> by >> bz) {
    if (i++ % 997) continue;
    const Acts::Vector3 pos(x + cfgDet.xOffset, y + cfgDet.yOffset, z + cfgDet.zOffset);
    auto r = mapDet->getField(pos, cacheDet);
    auto rt = mapTrk->getField(R * pos, cacheTrk);
    if (!r.ok() || !rt.ok()) {  // upper grid edge is outside the half-open grid
      check(r.ok() == rt.ok(), std::format("node ({}, {}, {}) inside one frame's grid only", x, y, z));
      ++nout;
      continue;
    }
    const Acts::Vector3 ref = Acts::Vector3(bx, by, bz) * 1000_T;
    maxd = std::max(maxd, (*r - ref).norm());
    maxdT = std::max(maxdT, (*rt - R * ref).norm());
    ++nchk;
  }
  check(maxd < 1e-9 * 1_T && maxdT < 1e-9 * 1_T, "grid nodes not reproduced");
  std::cout << std::format("node check: {} nodes, max |dB| = {:.3g} T (detector frame), {:.3g} T (tracking frame), "
                           "{} on the upper edge, skipped\n",
                           nchk, maxd / 1_T, maxdT / 1_T, nout);

  // 2) tracking frame = R B_det(R^T x_trk) at random points inside the map
  {
    std::mt19937_64 rng(4242);
    // detector-frame box well inside the grid (map x +-250, y +-70, z +-1500 plus the offsets)
    std::uniform_real_distribution<double> ux(-220 + cfgDet.xOffset, 220 + cfgDet.xOffset), uy(-65, 65),
        uz(-1450 + cfgDet.zOffset, 1450 + cfgDet.zOffset);
    double maxr = 0;
    long nr = 0;
    for (int k = 0; k < 200000; ++k) {
      const Acts::Vector3 pDet(ux(rng), uy(rng), uz(rng));
      auto bd = mapDet->getField(pDet, cacheDet);
      auto bt = mapTrk->getField(R * pDet, cacheTrk);
      check(bd.ok() && bt.ok(), std::format("random point ({}, {}, {}) outside the map", pDet.x(), pDet.y(), pDet.z()));
      if (!bd.ok() || !bt.ok()) continue;
      maxr = std::max(maxr, (*bt - R * *bd).norm());
      ++nr;
    }
    check(maxr < 1e-12 * 1_T, std::format("tracking-frame field differs from R B_det by {} T", maxr / 1_T));
    std::cout << std::format("random points: {} compared, max |B_trk(R x) - R B_det(x)| = {:.3g} T\n", nr,
                             maxr / 1_T);
  }

  // 3) B along the beam line, both frames, and the plateau in the tracking frame
  std::cout << "z_det=x_trk[mm]  Bx_det[T]  By_det[T]  Bz_det[T] | Bx_trk[T]  By_trk[T]  Bz_trk[T]\n";
  for (double zd : {-500., 0., 100., 300., 457.2, 600., 900., 1400.}) {
    auto r = mapDet->getField(Acts::Vector3(0, 0, zd), cacheDet);
    auto rt = mapTrk->getField(Acts::Vector3(zd, 0, 0), cacheTrk);
    if (!r.ok() || !rt.ok()) {
      std::cout << zd << "  outside\n";
      continue;
    }
    std::printf("%10.1f      %9.5f  %9.5f  %9.5f | %9.5f  %9.5f  %9.5f\n", zd, (*r)[0] / 1_T, (*r)[1] / 1_T,
                (*r)[2] / 1_T, (*rt)[0] / 1_T, (*rt)[1] / 1_T, (*rt)[2] / 1_T);
  }
  {
    double bzMin = 1e9, bzMax = -1e9, bTransMax = 0;
    for (double xt = 300; xt <= 600; xt += 5) {
      auto rt = mapTrk->getField(Acts::Vector3(xt, 0, 0), cacheTrk);
      check(rt.ok(), std::format("plateau point x_trk = {} outside the map", xt));
      if (!rt.ok()) continue;
      bzMin = std::min(bzMin, (*rt)[2] / 1_T);
      bzMax = std::max(bzMax, (*rt)[2] / 1_T);
      bTransMax = std::max(bTransMax, std::hypot((*rt)[0], (*rt)[1]) / 1_T);
    }
    check(bzMin > -0.90 && bzMax < -0.80, std::format("plateau B_z in [{}, {}] T, expected ~ -0.85 T", bzMin, bzMax));
    check(bTransMax < 0.01, std::format("plateau |B_x, B_y| up to {} T", bTransMax));
    std::cout << std::format("plateau (x_trk = z_det = 300..600 mm, beam line): B_z_trk in [{:.4f}, {:.4f}] T, "
                             "max |(B_x, B_y)_trk| = {:.2g} T\n",
                             bzMin, bzMax, bTransMax);
  }

  // 4) lcsim field samples (detector frame): compare in both frames
  if (argc > 2) {
    std::ifstream sf(argv[2]);
    check(bool(sf), std::string("cannot open ") + argv[2]);
    double maxs = 0, maxsT = 0, maxrel = 0;
    long ns = 0, nso = 0;
    std::string l;
    while (std::getline(sf, l)) {
      if (l.empty() || l[0] == '#') continue;
      std::istringstream is(l);
      is >> x >> y >> z >> bx >> by >> bz;
      const Acts::Vector3 pos(x, y, z), ref(bx, by, bz);
      auto r = mapDet->getField(pos, cacheDet);
      auto rt = mapTrk->getField(R * pos, cacheTrk);
      if (!r.ok() || !rt.ok()) {
        check(r.ok() == rt.ok(), std::format("sample ({}, {}, {}) inside one frame's grid only", x, y, z));
        ++nso;
        continue;
      }
      const double d = (*r / 1_T - ref).norm();
      maxs = std::max(maxs, d);
      maxsT = std::max(maxsT, (*rt / 1_T - R * ref).norm());
      if (ref.norm() > 0.1) maxrel = std::max(maxrel, d / ref.norm());
      ++ns;
    }
    check(ns > 0 && maxs < 1e-4 && maxsT < 1e-4, "lcsim samples disagree");
    std::cout << std::format("lcsim samples: {} compared ({} outside map), max |dB| = {:.3g} T (detector frame), "
                             "{:.3g} T (tracking frame, rotated samples), max rel. diff (|B|>0.1 T) = {:.3g}\n",
                             ns, nso, maxs, maxsT, maxrel);
  }
  std::cout << (nFail == 0 ? "ALL CHECKS PASSED" : std::format("{} CHECKS FAILED", nFail)) << "\n";
  return nFail == 0 ? 0 : 2;
}
