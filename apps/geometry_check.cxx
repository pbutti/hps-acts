// Validates the ACTS Gen3 tracking geometry built from the hps-java SVT export, in the tracking
// frame (default) or the detector frame:
//  1. structure: every sensor is a sensitive surface with a unique geometry id, the right transform
//     (JSON, rotated into the build frame with an independent copy of R), unchanged sensor-local
//     frame, bounds and material; it sits in its module-layer volume L1..L7 (4 or 8 sensors), with
//     sensitive ids ordered (top first, sensor layer, module); the sensorId lookup works; the
//     upstream volume starts at beam coordinate upstreamStart and contains the target;
//  2. navigation: straight lines from the target, generated in the detector frame and rotated into
//     the build frame, are propagated with the ACTS Navigator; the sensors it reports are compared
//     with a brute-force ray / rectangle intersection over the raw JSON (detector frame); the
//     material collected must equal sum(t / (X0 |cos|)).
// Exit code 0 = all checks passed.
//
// usage: geometry_check [--frame tracking|detector] [--envelope-beam mm] geometry.json [nRays=20000] [idmap_out.json]
#include "CheckTools.hpp"
#include "hpsacts/HpsGeometry.h"

#include <Acts/Definitions/Units.hpp>
#include <Acts/Geometry/CuboidVolumeBounds.hpp>
#include <Acts/Geometry/TrackingVolume.hpp>
#include <Acts/Material/HomogeneousSurfaceMaterial.hpp>
#include <Acts/Surfaces/RectangleBounds.hpp>

#include <cmath>
#include <format>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <vector>

using namespace Acts::UnitLiterals;

namespace {

int nFail = 0;

void check(bool ok, const std::string& what) {
  if (!ok) {
    ++nFail;
    if (nFail <= 30) std::cout << "FAIL: " << what << "\n";
  }
}

struct Hit {
  std::size_t sensor;
  double s;           // path length
  double edgeDist;    // distance to the nearest bounds edge (negative = outside)
  double cosIncidence;
};

/// Brute force: every sensor rectangle crossed by the line origin + s * dir, s > 0 (spec frame).
std::vector<Hit> bruteForce(const hpsacts::SvtSpec& spec, const Acts::Vector3& origin, const Acts::Vector3& dir,
                            double margin) {
  std::vector<Hit> hits;
  for (std::size_t i = 0; i < spec.sensors.size(); ++i) {
    const auto& sp = spec.sensors[i];
    const Acts::Vector3 n = sp.rotation.col(2);
    const double dn = n.dot(dir);
    if (std::abs(dn) < 1e-12) continue;
    const double s = n.dot(sp.translation - origin) / dn;
    if (s <= 0) continue;
    const Acts::Vector3 local = sp.rotation.transpose() * (origin + s * dir - sp.translation);
    const double du = sp.halfLengths.x() - std::abs(local.x() - sp.center.x());
    const double dv = sp.halfLengths.y() - std::abs(local.y() - sp.center.y());
    const double edge = std::min(du, dv);
    if (edge > -margin) hits.push_back({i, s, edge, std::abs(dn)});
  }
  std::ranges::sort(hits, {}, &Hit::s);
  return hits;
}

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> args;
  hpsacts::BuildOptions opt;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--frame" && i + 1 < argc) {
      opt.frame = hpsacts::parseFrame(argv[++i]);
    } else if (a == "--envelope-beam" && i + 1 < argc) {
      opt.envelopeBeam = std::stod(argv[++i]);
    } else {
      args.push_back(a);
    }
  }
  if (args.empty()) {
    std::cerr << "usage: geometry_check [--frame tracking|detector] [--envelope-beam mm] geometry.json [nRays=20000] "
                 "[idmap_out.json]\n";
    return 2;
  }
  const std::size_t nRays = args.size() > 1 ? std::stoul(args[1]) : 20000;
  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  const Acts::RotationMatrix3 rot = hpscheck::referenceDetToFrame(opt.frame);  // det -> build frame
  const int ib = opt.frame == hpsacts::Frame::Tracking ? 0 : 2;                // beam axis, written out

  auto logger = Acts::getDefaultLogger("HpsGeometry", Acts::Logging::WARNING);
  const hpsacts::SvtSpec json = hpsacts::readSvtJson(args[0]);  // raw JSON, detector frame
  hpsacts::HpsTrackingGeometry geo;
  try {
    geo = hpsacts::buildTrackingGeometry(json, gctx, opt, *logger);
  } catch (const std::exception& e) {
    std::cout << "BUILD FAILED: " << e.what() << "\n";
    return 1;
  }
  std::cout << "detector " << json.detector << " (alignment from " << json.alignmentSource << "), "
            << json.sensors.size() << " sensors, built in the " << hpsacts::frameName(geo.frame) << " frame\n";
  check(geo.frame == opt.frame && geo.spec.frame == opt.frame, "geometry not built in the requested frame");

  // ------------------------------------------------------------------ 1. structure
  std::size_t nSensitive = 0;
  geo.trackingGeometry->visitSurfaces([&](const Acts::Surface* s) {
    ++nSensitive;
    check(geo.byGeometryId.contains(s->geometryId().value()),
          std::format("sensitive surface {} is not an HPS sensor", s->geometryId().value()));
  });
  check(nSensitive == json.sensors.size(),
        std::format("{} sensitive surfaces, expected {}", nSensitive, json.sensors.size()));
  std::size_t nVolumes = 0;
  geo.trackingGeometry->visitVolumes([&](const Acts::TrackingVolume*) { ++nVolumes; });
  double maxTransformDiff = 0, maxLocalDiff = 0;
  std::map<const Acts::TrackingVolume*, std::vector<std::size_t>> sensorsByVolume;
  for (std::size_t i = 0; i < geo.elements.size(); ++i) {
    const auto& sp = json.sensors[i];
    const Acts::Surface& surf = geo.elements[i]->surface();
    const Acts::Transform3& t = surf.localToGlobalTransform(gctx);
    // transform = JSON rotated into the build frame
    maxTransformDiff = std::max({maxTransformDiff, (t.translation() - rot * sp.translation).norm(),
                                 (t.linear() - rot * sp.rotation).norm()});
    // the sensor-local frame is unchanged: a JSON point at local (u, v, 0), rotated into the build
    // frame, has the same local coordinates on the ACTS surface
    for (double a : {-1., 0., 1.})
      for (double b : {-1., 0., 1.}) {
        const Acts::Vector2 uv(sp.center.x() + a * sp.halfLengths.x(), sp.center.y() + b * sp.halfLengths.y());
        const Acts::Vector3 pDet = sp.rotation * Acts::Vector3(uv.x(), uv.y(), 0) + sp.translation;
        auto loc = surf.globalToLocal(gctx, rot * pDet, rot * sp.rotation.col(2));
        check(loc.ok(), sp.name + ": globalToLocal failed");
        if (loc.ok()) maxLocalDiff = std::max(maxLocalDiff, (*loc - uv).norm());
      }
    // bounds = physical silicon box
    const auto* rb = dynamic_cast<const Acts::RectangleBounds*>(&surf.bounds());
    check(rb != nullptr, sp.name + ": bounds are not a rectangle");
    if (rb != nullptr) {
      check(std::abs(rb->halfLengthX() - sp.halfLengths.x()) < 1e-12 &&
                std::abs(rb->halfLengthY() - sp.halfLengths.y()) < 1e-12,
            sp.name + ": rectangle half lengths differ from the silicon box");
    }
    // material: one homogeneous slab, thickness / X0 as in the JSON
    const auto* hm = dynamic_cast<const Acts::HomogeneousSurfaceMaterial*>(surf.surfaceMaterial());
    check(hm != nullptr, sp.name + ": no homogeneous surface material");
    if (hm != nullptr) {
      const auto& slab = hm->materialSlab();
      const auto& m = json.materials.at(sp.slabs.at(0).material);
      check(std::abs(slab.thickness() - 2 * sp.halfLengths.z()) < 1e-6,
            std::format("{}: slab thickness {} mm", sp.name, slab.thickness()));
      check(std::abs(slab.thicknessInX0() - 2 * sp.halfLengths.z() / m.x0) < 1e-6 * slab.thicknessInX0(),
            std::format("{}: thickness in X0 {} vs {}", sp.name, slab.thicknessInX0(), 2 * sp.halfLengths.z() / m.x0));
    }
    // lookups
    check(geo.findBySensorId(sp.sensorId) == geo.elements[i].get(), sp.name + ": findBySensorId wrong");
    check(geo.findByGeometryId(surf.geometryId().value()) == geo.elements[i].get(),
          sp.name + ": findByGeometryId wrong");
    check(geo.elements[i]->spec().name == sp.name, sp.name + ": element order differs from the JSON");
    // the sensor centre lies in the module-layer volume that holds the surface
    auto vol = geo.trackingGeometry->resolveLowestTrackingVolume(gctx, rot * sp.translation);
    bool contains = false;
    if (vol.ok() && *vol != nullptr) {
      for (const auto& s : (*vol)->surfaces()) contains |= (&s == &surf);
      check((*vol)->volumeName() == std::format("L{}", sp.moduleLayer()),
            std::format("{}: in volume {}, expected L{}", sp.name, (*vol)->volumeName(), sp.moduleLayer()));
      sensorsByVolume[*vol].push_back(i);
    }
    check(contains, sp.name + ": not registered in the volume that contains its centre");
  }
  check(maxTransformDiff < 1e-12, std::format("surface transforms differ from R x JSON by {}", maxTransformDiff));
  check(maxLocalDiff < 1e-9, std::format("sensor-local coordinates differ from the JSON by {} mm", maxLocalDiff));

  // module-layer volumes: 7, with 4 (L1-L4) or 8 (L5-L7) sensors, sensitive ids by (top, layer, module)
  check(sensorsByVolume.size() == 7, std::format("{} distinct sensor volumes, expected 7", sensorsByVolume.size()));
  check(geo.moduleLayers.size() == 7, std::format("{} module layers, expected 7", geo.moduleLayers.size()));
  for (const auto& [vol, idx] : sensorsByVolume) {
    const int ml = json.sensors[idx.front()].moduleLayer();
    const std::size_t nExpected = ml <= 4 ? 4 : 8;
    check(idx.size() == nExpected && vol->surfaces().size() == nExpected,
          std::format("{}: {} sensors, expected {}", vol->volumeName(), idx.size(), nExpected));
    std::vector<std::size_t> byId = idx, byKey = idx;
    std::ranges::sort(byId, {}, [&](std::size_t i) { return geo.elements[i]->surface().geometryId().sensitive(); });
    std::ranges::sort(byKey, {}, [&](std::size_t i) {
      const auto& s = json.sensors[i];
      return std::tuple(!s.top, s.layer, s.module);
    });
    check(byId == byKey, vol->volumeName() + ": sensitive ids not ordered by (top first, layer, module)");
    for (std::size_t k = 0; k < byId.size(); ++k) {
      const auto& s = json.sensors[byId[k]];
      const auto gid = geo.elements[byId[k]]->surface().geometryId();
      check(gid.sensitive() == k + 1 && gid.volume() == vol->geometryId().volume() && gid.layer() == 0,
            std::format("{}: geometry id {} not (volume {}, sensitive {})", s.name, gid.value(),
                        vol->geometryId().volume(), k + 1));
      check(s.top == (k < byId.size() / 2), s.name + ": top/bottom not recoverable from the sensitive index");
      check(s.moduleLayer() == ml, s.name + ": wrong module layer in " + vol->volumeName());
    }
  }
  double prevMax = -1e9;
  for (const auto& ml : geo.moduleLayers) {
    check(ml.volume != nullptr && sensorsByVolume.contains(ml.volume), ml.name + ": volume pointer not resolved");
    if (ml.volume == nullptr) continue;
    const auto* cb = dynamic_cast<const Acts::CuboidVolumeBounds*>(&ml.volume->volumeBounds());
    const double mid = ml.volume->localToGlobalTransform(gctx).translation()[ib];
    const double half = cb ? cb->get(static_cast<Acts::CuboidVolumeBounds::BoundValues>(ib)) : 0;
    check(cb != nullptr && std::abs(mid - half - ml.volumeMin) < 1e-9 && std::abs(mid + half - ml.volumeMax) < 1e-9,
          std::format("{}: volume spans [{}, {}] along the beam, ModuleLayerInfo says [{}, {}]", ml.name, mid - half,
                      mid + half, ml.volumeMin, ml.volumeMax));
    check(ml.volume->localToGlobalTransform(gctx).linear().isIdentity(1e-15), ml.name + ": volume is rotated");
    // sensors +- envelope inside the volume; volumes contiguous along the beam (Midpoint attachment)
    check(ml.volumeMin <= ml.sensorMin - opt.envelopeBeam + 1e-9 && ml.sensorMax + opt.envelopeBeam - 1e-9 <= ml.volumeMax,
          std::format("{}: volume [{}, {}] does not contain the sensors [{}, {}] +- {} mm", ml.name, ml.volumeMin,
                      ml.volumeMax, ml.sensorMin, ml.sensorMax, opt.envelopeBeam));
    check(&ml == &geo.moduleLayers.front() ? std::abs(ml.volumeMin - (ml.sensorMin - opt.envelopeBeam)) < 1e-9
                                           : std::abs(ml.volumeMin - prevMax) < 1e-9,
          ml.name + ": volume does not start where the previous one ends");
    prevMax = ml.volumeMax;
    // numbering scheme: Upstream = volume 1, module layer k = volume k + 1
    check(ml.volume->geometryId().volume() == static_cast<std::uint64_t>(ml.moduleLayer + 1),
          std::format("{}: volume id {}, expected {}", ml.name, ml.volume->geometryId().volume(), ml.moduleLayer + 1));
    std::cout << std::format("  {:3s} volume id {:2d}  {} sensors  sensors [{:7.2f}, {:7.2f}]  volume [{:7.2f}, "
                             "{:7.2f}] mm along the beam\n",
                             ml.name, ml.volume->geometryId().volume(), ml.sensors.size(), ml.sensorMin, ml.sensorMax,
                             ml.volumeMin, ml.volumeMax);
  }
  if (!geo.moduleLayers.empty() && geo.moduleLayers.front().volume != nullptr) {
    const auto* v = geo.moduleLayers.front().volume;
    const Acts::Vector3 c = v->localToGlobalTransform(gctx).translation();
    const auto h = v->volumeBounds().values();
    const char* axes = "xyz";
    const int a1 = (ib + 1) % 3, a2 = (ib + 2) % 3;
    std::cout << std::format("  common transverse window: {} [{:.2f}, {:.2f}] mm, {} [{:.2f}, {:.2f}] mm\n", axes[a1],
                             c[a1] - h[a1], c[a1] + h[a1], axes[a2], c[a2] - h[a2], c[a2] + h[a2]);
  }
  geo.trackingGeometry->visitVolumes([&](const Acts::TrackingVolume* v) {
    std::cout << std::format("  volume {:2d} {}\n", v->geometryId().volume(), v->volumeName());
  });
  // upstream volume: contains the target and starts at upstreamStart along the beam axis
  auto beamPoint = [&](double b) {
    Acts::Vector3 p = Acts::Vector3::Zero();
    p[ib] = b;
    return p;
  };
  auto volName = [&](const Acts::Vector3& p) -> std::string {
    auto v = geo.trackingGeometry->resolveLowestTrackingVolume(gctx, p);
    return (v.ok() && *v != nullptr) ? (*v)->volumeName() : std::string("<none>");
  };
  check(volName(beamPoint(0)) == "Upstream", "the target is in volume " + volName(beamPoint(0)));
  {
    auto up = geo.trackingGeometry->resolveLowestTrackingVolume(gctx, beamPoint(0));
    check(up.ok() && *up != nullptr && (*up)->geometryId().volume() == 1, "the upstream volume is not volume 1");
  }
  check(volName(beamPoint(opt.upstreamStart + 0.1)) == "Upstream" &&
            volName(beamPoint(opt.upstreamStart - 0.1)) != "Upstream",
        std::format("the upstream volume does not start at beam coordinate {} mm", opt.upstreamStart));
  std::cout << "structure: " << nSensitive << " sensitive surfaces, " << nVolumes << " tracking volumes, "
            << sensorsByVolume.size() << " module-layer volumes, max transform difference " << maxTransformDiff
            << ", max sensor-local difference " << maxLocalDiff << " mm\n";

  // ------------------------------------------------------------------ 2. navigation
  hpscheck::RayPropagator prop(geo, *logger);
  const Acts::Vector3 origin(0, 0, 0);
  std::size_t nRaysWithHits = 0, nHitsTotal = 0, nEdgeSkipped = 0, nMismatch = 0, nPropFail = 0;
  double maxMatDiff = 0;
  // rays in the detector frame (first one per sensor centre, then random), brute force on the raw JSON
  const auto dirs = hpscheck::detectorFrameRays(json, nRays);
  for (std::size_t r = 0; r < dirs.size(); ++r) {
    const Acts::Vector3 dir = dirs[r];
    const auto expected = bruteForce(json, origin, dir, 1e-3);
    // skip rays that pass within 1 um of a sensor edge: inside/outside is tolerance dependent there
    bool nearEdge = false;
    for (const auto& h : expected) nearEdge |= std::abs(h.edgeDist) < 1e-3;
    if (nearEdge) {
      ++nEdgeSkipped;
      continue;
    }
    std::vector<std::size_t> expectedIdx;
    double expectedX0 = 0;
    for (const auto& h : expected) {
      if (h.edgeDist <= 0) continue;
      expectedIdx.push_back(h.sensor);
      const auto& sp = json.sensors[h.sensor];
      expectedX0 += 2 * sp.halfLengths.z() / json.materials.at(sp.slabs.at(0).material).x0 / h.cosIncidence;
    }
    const auto res = prop.propagate(gctx, rot * origin, rot * dir);
    if (!res.ok) {
      ++nPropFail;
      check(false, std::format("ray {}: propagation failed: {}", r, res.error));
      continue;
    }
    if (res.sensors != expectedIdx) {
      ++nMismatch;
      std::string e, f;
      for (auto i : expectedIdx) e += json.sensors[i].name + " ";
      for (auto i : res.sensors) f += json.sensors[i].name + " ";
      check(false, std::format("ray {} dir_det ({:.4f},{:.4f},{:.4f}): expected [{}] navigator [{}]", r, dir.x(),
                               dir.y(), dir.z(), e, f));
    }
    const double diff = std::abs(res.materialInX0 - expectedX0);
    maxMatDiff = std::max(maxMatDiff, diff);
    check(diff < 1e-6 * std::max(expectedX0, 1e-3),
          std::format("ray {}: material {} X0, expected {} X0", r, res.materialInX0, expectedX0));
    if (r < json.sensors.size()) {
      check(std::ranges::find(res.sensors, r) != res.sensors.end(),
            "ray to the centre of " + json.sensors[r].name + " does not hit it");
    }
    if (!res.sensors.empty()) ++nRaysWithHits;
    nHitsTotal += res.sensors.size();
  }
  std::cout << std::format(
      "navigation: {} rays ({} to sensor centres), {} skipped within 1 um of an edge, {} with hits, {} sensor "
      "crossings, {} mismatches, {} propagation failures, max |material - expected| = {:.3g} X0\n",
      dirs.size(), json.sensors.size(), nEdgeSkipped, nRaysWithHits, nHitsTotal, nMismatch, nPropFail, maxMatDiff);

  // ------------------------------------------------------------------ id map
  if (args.size() > 2) {
    std::ofstream out(args[2]);
    out << "[\n";
    for (std::size_t i = 0; i < geo.elements.size(); ++i) {
      const auto& sp = json.sensors[i];
      const Acts::Surface& surf = geo.elements[i]->surface();
      const auto gid = surf.geometryId();
      std::string volumeName = "?";
      for (const auto& ml : geo.moduleLayers)
        if (ml.volume != nullptr && ml.volume->geometryId().volume() == gid.volume()) volumeName = ml.name;
      out << std::format(
          "  {{\"sensor_id\": {}, \"name\": \"{}\", \"layer\": {}, \"module_layer\": {}, \"top\": {}, \"axial\": {}, "
          "\"module\": {}, \"geometry_id\": {}, \"volume\": {}, \"volume_name\": \"{}\", \"layer_id\": {}, "
          "\"sensitive\": {}}}{}\n",
          sp.sensorId, sp.name, sp.layer, sp.moduleLayer(), sp.top, sp.axial, sp.module, gid.value(), gid.volume(),
          volumeName, gid.layer(), gid.sensitive(), i + 1 < geo.elements.size() ? "," : "");
    }
    out << "]\n";
    std::cout << "wrote " << args[2] << " (geometry ids do not depend on the frame)\n";
  }

  std::cout << (nFail == 0 ? "ALL CHECKS PASSED" : std::format("{} CHECKS FAILED", nFail)) << "\n";
  return nFail == 0 ? 0 : 1;
}
