// Checks that the tracking-frame geometry is the detector-frame geometry rotated by
// R = detToTracking() (x_trk = z_det, y_trk = x_det, z_trk = y_det):
//  - hpsacts::detToTracking() equals an independent copy of R;
//  - sensor by sensor: transform_trk = R transform_det (translation and rotation), identical bounds,
//    material and geometry ids;
//  - volume by volume: same names and ids, centre_trk = R centre_det, cuboid half lengths permuted;
//  - navigation: the same rays (det frame, rotated for the tracking build) cross the same sensors
//    in the same order, at positions related by R, with the same material.
// Exit code 0 = all checks passed.
//
// usage: frame_check geometry.json [nRays=5000]
#include "CheckTools.hpp"
#include "hpsacts/HpsGeometry.h"

#include <Acts/Geometry/CuboidVolumeBounds.hpp>
#include <Acts/Geometry/TrackingVolume.hpp>
#include <Acts/Material/HomogeneousSurfaceMaterial.hpp>

#include <cmath>
#include <format>
#include <iostream>
#include <string>
#include <vector>

namespace {

int nFail = 0;

void check(bool ok, const std::string& what) {
  if (!ok) {
    ++nFail;
    if (nFail <= 30) std::cout << "FAIL: " << what << "\n";
  }
}

struct VolInfo {
  std::string name;
  std::uint64_t id;
  Acts::Vector3 centre;
  Acts::RotationMatrix3 rotation;
  std::vector<double> bounds;
  bool cuboid;
};

std::vector<VolInfo> volumes(const hpsacts::HpsTrackingGeometry& geo, const Acts::GeometryContext& gctx) {
  std::vector<VolInfo> out;
  geo.trackingGeometry->visitVolumes([&](const Acts::TrackingVolume* v) {
    out.push_back({v->volumeName(), v->geometryId().value(), v->localToGlobalTransform(gctx).translation(),
                   v->localToGlobalTransform(gctx).linear(),
                   v->volumeBounds().values(),
                   dynamic_cast<const Acts::CuboidVolumeBounds*>(&v->volumeBounds()) != nullptr});
  });
  return out;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: frame_check geometry.json [nRays=5000]\n";
    return 2;
  }
  const std::size_t nRays = argc > 2 ? std::stoul(argv[2]) : 5000;
  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  auto logger = Acts::getDefaultLogger("HpsGeometry", Acts::Logging::WARNING);

  const Acts::RotationMatrix3 R = hpscheck::referenceDetToTracking();
  check((hpsacts::detToTracking() - R).norm() == 0, "hpsacts::detToTracking() is not [[0,0,1],[1,0,0],[0,1,0]]");

  const hpsacts::SvtSpec json = hpsacts::readSvtJson(argv[1]);
  hpsacts::BuildOptions optDet, optTrk;
  optDet.frame = hpsacts::Frame::Detector;
  optTrk.frame = hpsacts::Frame::Tracking;
  hpsacts::HpsTrackingGeometry det, trk;
  try {
    det = hpsacts::buildTrackingGeometry(json, gctx, optDet, *logger);
    trk = hpsacts::buildTrackingGeometry(json, gctx, optTrk, *logger);
  } catch (const std::exception& e) {
    std::cout << "BUILD FAILED: " << e.what() << "\n";
    return 1;
  }
  std::cout << "detector " << json.detector << ": " << json.sensors.size() << " sensors\n";

  // toFrame round trip
  {
    const auto back = hpsacts::toFrame(trk.spec, hpsacts::Frame::Detector);
    double d = 0;
    for (std::size_t i = 0; i < json.sensors.size(); ++i) {
      d = std::max({d, (back.sensors[i].translation - json.sensors[i].translation).norm(),
                    (back.sensors[i].rotation - json.sensors[i].rotation).norm()});
    }
    for (std::size_t i = 0; i < json.motherVolumes.size(); ++i) {
      d = std::max(d, (trk.spec.motherVolumes[i].translation - R * json.motherVolumes[i].translation).norm());
      d = std::max(d, (trk.spec.motherVolumes[i].rotation - R * json.motherVolumes[i].rotation).norm());
    }
    for (std::size_t i = 0; i < json.passiveVolumes.size(); ++i) {
      d = std::max(d, (trk.spec.passiveVolumes[i].translation - R * json.passiveVolumes[i].translation).norm());
      d = std::max(d, (trk.spec.passiveVolumes[i].rotation - R * json.passiveVolumes[i].rotation).norm());
    }
    check(d < 1e-12, std::format("toFrame: volume placements / round trip differ by {}", d));
  }

  // ------------------------------------------------------------------ sensors
  check(det.elements.size() == trk.elements.size(), "different number of sensors");
  double maxDt = 0, maxDr = 0;
  std::size_t nIdDiff = 0;
  for (std::size_t i = 0; i < det.elements.size() && i < trk.elements.size(); ++i) {
    const Acts::Surface& sd = det.elements[i]->surface();
    const Acts::Surface& st = trk.elements[i]->surface();
    const auto& td = sd.localToGlobalTransform(gctx);
    const auto& tt = st.localToGlobalTransform(gctx);
    maxDt = std::max(maxDt, (tt.translation() - R * td.translation()).norm());
    maxDr = std::max(maxDr, (tt.linear() - R * td.linear()).norm());
    check(sd.bounds().values() == st.bounds().values(), json.sensors[i].name + ": bounds differ");
    const auto* md = dynamic_cast<const Acts::HomogeneousSurfaceMaterial*>(sd.surfaceMaterial());
    const auto* mt = dynamic_cast<const Acts::HomogeneousSurfaceMaterial*>(st.surfaceMaterial());
    check(md && mt && md->materialSlab().thicknessInX0() == mt->materialSlab().thicknessInX0() &&
              md->materialSlab().thickness() == mt->materialSlab().thickness(),
          json.sensors[i].name + ": material differs");
    if (sd.geometryId() != st.geometryId()) {
      ++nIdDiff;
      check(false, std::format("{}: geometry id {} (det) vs {} (trk)", json.sensors[i].name, sd.geometryId().value(),
                               st.geometryId().value()));
    }
    check(det.findBySensorId(json.sensors[i].sensorId) == det.elements[i].get() &&
              trk.findBySensorId(json.sensors[i].sensorId) == trk.elements[i].get(),
          json.sensors[i].name + ": sensorId lookup");
  }
  check(maxDt < 1e-12, std::format("sensor translations: max |t_trk - R t_det| = {}", maxDt));
  check(maxDr < 1e-12, std::format("sensor rotations: max |M_trk - R M_det| = {}", maxDr));
  std::cout << std::format("sensors: max |t_trk - R t_det| = {:.3g} mm, max |M_trk - R M_det| = {:.3g}, {} geometry "
                           "id differences\n",
                           maxDt, maxDr, nIdDiff);

  // ------------------------------------------------------------------ volumes
  const auto vd = volumes(det, gctx), vt = volumes(trk, gctx);
  check(vd.size() == vt.size(), std::format("{} volumes (det) vs {} (trk)", vd.size(), vt.size()));
  double maxDc = 0, maxDh = 0;
  for (std::size_t i = 0; i < vd.size() && i < vt.size(); ++i) {
    check(vd[i].name == vt[i].name && vd[i].id == vt[i].id,
          std::format("volume {}: {} / {} (det) vs {} / {} (trk)", i, vd[i].name, vd[i].id, vt[i].name, vt[i].id));
    maxDc = std::max(maxDc, (vt[i].centre - R * vd[i].centre).norm());
    check(vd[i].cuboid && vt[i].cuboid && vd[i].rotation.isIdentity(1e-15) && vt[i].rotation.isIdentity(1e-15),
          vd[i].name + ": not an axis-aligned cuboid");
    if (vd[i].cuboid && vt[i].cuboid) {
      const Acts::Vector3 hd(vd[i].bounds[0], vd[i].bounds[1], vd[i].bounds[2]);
      const Acts::Vector3 ht(vt[i].bounds[0], vt[i].bounds[1], vt[i].bounds[2]);
      maxDh = std::max(maxDh, (ht - R * hd).norm());
    }
  }
  check(maxDc < 1e-9, std::format("volume centres: max |c_trk - R c_det| = {}", maxDc));
  check(maxDh < 1e-9, std::format("volume half lengths: max |h_trk - R h_det| = {}", maxDh));
  check(det.moduleLayers.size() == trk.moduleLayers.size(), "different number of module layers");
  for (std::size_t i = 0; i < det.moduleLayers.size() && i < trk.moduleLayers.size(); ++i) {
    const auto &a = det.moduleLayers[i], &b = trk.moduleLayers[i];
    check(a.name == b.name && a.sensors == b.sensors && std::abs(a.volumeMin - b.volumeMin) < 1e-9 &&
              std::abs(a.volumeMax - b.volumeMax) < 1e-9,
          a.name + ": module layer differs between frames");
  }
  std::cout << std::format("volumes: {} in both frames, max |c_trk - R c_det| = {:.3g} mm, max |h_trk - R h_det| = "
                           "{:.3g} mm\n",
                           vd.size(), maxDc, maxDh);

  // ------------------------------------------------------------------ navigation
  hpscheck::RayPropagator pd(det, *logger), pt(trk, *logger);
  const auto dirs = hpscheck::detectorFrameRays(json, nRays, 777);
  std::size_t nMismatch = 0, nFailProp = 0, nCross = 0;
  double maxDp = 0, maxDm = 0;
  for (std::size_t r = 0; r < dirs.size(); ++r) {
    const auto a = pd.propagate(gctx, Acts::Vector3::Zero(), dirs[r]);
    const auto b = pt.propagate(gctx, Acts::Vector3::Zero(), R * dirs[r]);
    if (!a.ok || !b.ok) {
      ++nFailProp;
      check(false, std::format("ray {}: propagation failed ({} / {})", r, a.error, b.error));
      continue;
    }
    if (a.sensors != b.sensors) {
      ++nMismatch;
      check(false, std::format("ray {}: {} sensors (det) vs {} (trk), sequences differ", r, a.sensors.size(),
                               b.sensors.size()));
      continue;
    }
    nCross += a.sensors.size();
    for (std::size_t k = 0; k < a.sensors.size(); ++k) {
      maxDp = std::max(maxDp, (b.positions[k] - R * a.positions[k]).norm());
    }
    maxDm = std::max(maxDm, std::abs(a.materialInX0 - b.materialInX0));
  }
  check(maxDp < 1e-6, std::format("crossing positions: max |p_trk - R p_det| = {} mm", maxDp));
  check(maxDm < 1e-9, std::format("material: max difference {} X0", maxDm));
  check(nCross > 0, "no sensor crossings at all");
  std::cout << std::format("navigation: {} rays, {} sensor crossings, {} sequence mismatches, {} propagation failures, "
                           "max |p_trk - R p_det| = {:.3g} mm, max material difference {:.3g} X0\n",
                           dirs.size(), nCross, nMismatch, nFailProp, maxDp, maxDm);

  std::cout << (nFail == 0 ? "ALL CHECKS PASSED" : std::format("{} CHECKS FAILED", nFail)) << "\n";
  return nFail == 0 ? 0 : 1;
}
