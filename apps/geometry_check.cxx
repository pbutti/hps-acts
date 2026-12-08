// Validates the ACTS Gen3 tracking geometry built from the hps-java SVT export:
//  1. structure: every sensor is a sensitive surface with a unique geometry id, the right
//     transform, bounds and material, and sits in its own layer volume;
//  2. navigation: straight lines from the target are propagated with the ACTS Navigator and
//     the sensors it reports are compared with a brute-force ray / rectangle intersection
//     over all 40 sensors; the material collected must equal sum(t / (X0 |cos|)).
// Exit code 0 = all checks passed.
//
// usage: geometry_check geometry.json [nRays=20000] [idmap_out.json]
#include "hpsacts/HpsGeometry.h"

#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/BoundTrackParameters.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>
#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <Acts/Material/HomogeneousSurfaceMaterial.hpp>
#include <Acts/Propagator/ActorList.hpp>
#include <Acts/Propagator/MaterialInteractor.hpp>
#include <Acts/Propagator/Navigator.hpp>
#include <Acts/Propagator/Propagator.hpp>
#include <Acts/Propagator/StraightLineStepper.hpp>
#include <Acts/Propagator/SurfaceCollector.hpp>
#include <Acts/Surfaces/RectangleBounds.hpp>

#include <cmath>
#include <format>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <string>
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

/// Brute force: every sensor rectangle crossed by the line origin + s * dir, s > 0.
std::vector<Hit> bruteForce(const hpsacts::HpsTrackingGeometry& geo, const Acts::Vector3& origin,
                            const Acts::Vector3& dir, double margin) {
  std::vector<Hit> hits;
  for (std::size_t i = 0; i < geo.spec.sensors.size(); ++i) {
    const auto& sp = geo.spec.sensors[i];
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
  if (argc < 2) {
    std::cerr << "usage: geometry_check geometry.json [nRays=20000] [idmap_out.json]\n";
    return 2;
  }
  const std::size_t nRays = argc > 2 ? std::stoul(argv[2]) : 20000;
  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  const Acts::MagneticFieldContext mctx;

  auto logger = Acts::getDefaultLogger("HpsGeometry", Acts::Logging::WARNING);
  hpsacts::HpsTrackingGeometry geo = hpsacts::buildTrackingGeometry(hpsacts::readSvtJson(argv[1]), gctx, {}, *logger);
  const auto& spec = geo.spec;
  std::cout << "detector " << spec.detector << " (alignment from " << spec.alignmentSource << "), "
            << spec.sensors.size() << " sensors\n";

  // ------------------------------------------------------------------ 1. structure
  std::size_t nSensitive = 0;
  geo.trackingGeometry->visitSurfaces([&](const Acts::Surface* s) {
    ++nSensitive;
    check(geo.byGeometryId.contains(s->geometryId().value()),
          std::format("sensitive surface {} is not an HPS sensor", s->geometryId().value()));
  });
  check(nSensitive == spec.sensors.size(), std::format("{} sensitive surfaces, expected {}", nSensitive,
                                                       spec.sensors.size()));
  std::set<const Acts::TrackingVolume*> volumesSeen;
  std::size_t nVolumes = 0;
  geo.trackingGeometry->visitVolumes([&](const Acts::TrackingVolume*) { ++nVolumes; });
  double maxTransformDiff = 0;
  for (std::size_t i = 0; i < geo.elements.size(); ++i) {
    const auto& sp = spec.sensors[i];
    const Acts::Surface& surf = geo.elements[i]->surface();
    const Acts::Transform3& t = surf.localToGlobalTransform(gctx);
    maxTransformDiff = std::max({maxTransformDiff, (t.translation() - sp.translation).norm(),
                                 (t.linear() - sp.rotation).norm()});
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
      const auto& m = spec.materials.at(sp.slabs.at(0).material);
      check(std::abs(slab.thickness() - 2 * sp.halfLengths.z()) < 1e-6,
            std::format("{}: slab thickness {} mm", sp.name, slab.thickness()));
      check(std::abs(slab.thicknessInX0() - 2 * sp.halfLengths.z() / m.x0) < 1e-6 * slab.thicknessInX0(),
            std::format("{}: thickness in X0 {} vs {}", sp.name, slab.thicknessInX0(), 2 * sp.halfLengths.z() / m.x0));
    }
    // the sensor centre lies in a volume that contains the surface, one volume per (layer, half)
    const Acts::TrackingVolume* vol = geo.trackingGeometry->lowestTrackingVolume(gctx, sp.translation);
    bool contains = false;
    if (vol != nullptr) {
      for (const auto& s : vol->surfaces()) contains |= (&s == &surf);
    }
    check(contains, sp.name + ": not registered in the volume that contains its centre");
    if (vol != nullptr) volumesSeen.insert(vol);
  }
  check(maxTransformDiff < 1e-12, std::format("surface transforms differ from the JSON by {}", maxTransformDiff));
  check(volumesSeen.size() == 28, std::format("{} distinct sensor volumes, expected 28 (14 layers x 2)",
                                              volumesSeen.size()));
  std::cout << "structure: " << nSensitive << " sensitive surfaces, " << nVolumes << " tracking volumes, "
            << volumesSeen.size() << " sensor layer volumes, max transform difference " << maxTransformDiff << "\n";

  // ------------------------------------------------------------------ 2. navigation
  using Stepper = Acts::StraightLineStepper;
  using Prop = Acts::Propagator<Stepper, Acts::Navigator>;
  Acts::Navigator::Config ncfg{geo.trackingGeometry};
  ncfg.resolveSensitive = true;
  ncfg.resolveMaterial = true;
  ncfg.resolvePassive = false;
  Prop prop(Stepper{}, Acts::Navigator(ncfg, logger->clone("Navigator")), logger->clone("Propagator"));
  using Actors = Acts::ActorList<Acts::DefaultActor, Acts::SurfaceCollector<>, Acts::MaterialInteractor>;

  std::mt19937_64 rng(12345);
  // rays from the target towards the SVT acceptance (and some beyond it, and the beam gap)
  std::uniform_real_distribution<double> slopeX(-0.25, 0.35), slopeY(-0.09, 0.09);
  const Acts::Vector3 origin(0, 0, 0);
  std::size_t nRaysWithHits = 0, nHitsTotal = 0, nEdgeSkipped = 0, nMismatch = 0, nPropFail = 0;
  double maxMatDiff = 0;
  // first one ray to the active centre of every sensor, then random rays
  std::vector<Acts::Vector3> dirs;
  for (const auto& sp : spec.sensors) dirs.push_back((sp.translation - origin).normalized());
  for (std::size_t i = 0; i < nRays; ++i) dirs.push_back(Acts::Vector3(slopeX(rng), slopeY(rng), 1).normalized());

  for (std::size_t r = 0; r < dirs.size(); ++r) {
    const Acts::Vector3 dir = dirs[r];
    const auto expected = bruteForce(geo, origin, dir, 1e-3);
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
      const auto& sp = spec.sensors[h.sensor];
      expectedX0 += 2 * sp.halfLengths.z() / spec.materials.at(sp.slabs.at(0).material).x0 / h.cosIncidence;
    }

    const auto start = Acts::BoundTrackParameters::createCurvilinear(
        Acts::Vector4(origin.x(), origin.y(), origin.z(), 0), dir, 1 / 1_GeV, std::nullopt,
        Acts::ParticleHypothesis::electron());
    Prop::Options<Actors> options(gctx, mctx);
    options.pathLimit = 3_m;
    options.stepping.maxStepSize = 1_m;
    auto& mi = options.actor.get<Acts::MaterialInteractor>();
    mi.energyLoss = false;
    mi.multipleScattering = false;
    mi.recordInteractions = true;
    auto state = prop.makeState(options);
    auto result = prop.propagate(state, start);
    if (!result.ok()) {
      ++nPropFail;
      check(false, std::format("ray {}: propagation failed: {}", r, result.error().message()));
      continue;
    }
    std::vector<std::size_t> found;
    for (const auto& h : state.actor.get<Acts::SurfaceCollector<>::State>().collected) {
      auto it = geo.byGeometryId.find(h.surface->geometryId().value());
      if (it != geo.byGeometryId.end()) found.push_back(it->second);
    }
    const auto& mat = state.actor.get<Acts::MaterialInteractor::State>();
    if (found != expectedIdx) {
      ++nMismatch;
      std::string e, f;
      for (auto i : expectedIdx) e += spec.sensors[i].name + " ";
      for (auto i : found) f += spec.sensors[i].name + " ";
      check(false, std::format("ray {} dir ({:.4f},{:.4f},{:.4f}): expected [{}] navigator [{}]", r, dir.x(), dir.y(),
                               dir.z(), e, f));
    }
    const double diff = std::abs(mat.materialInX0 - expectedX0);
    maxMatDiff = std::max(maxMatDiff, diff);
    check(diff < 1e-6 * std::max(expectedX0, 1e-3),
          std::format("ray {}: material {} X0, expected {} X0", r, mat.materialInX0, expectedX0));
    if (r < spec.sensors.size()) {
      bool hitTarget = false;
      for (auto i : found) hitTarget |= (i == r);
      check(hitTarget, "ray to the centre of " + spec.sensors[r].name + " does not hit it");
    }
    if (!found.empty()) ++nRaysWithHits;
    nHitsTotal += found.size();
  }
  std::cout << std::format(
      "navigation: {} rays ({} to sensor centres), {} skipped within 1 um of an edge, {} with hits, {} sensor "
      "crossings, {} mismatches, {} propagation failures, max |material - expected| = {:.3g} X0\n",
      dirs.size(), spec.sensors.size(), nEdgeSkipped, nRaysWithHits, nHitsTotal, nMismatch, nPropFail, maxMatDiff);

  // ------------------------------------------------------------------ id map
  if (argc > 3) {
    std::ofstream out(argv[3]);
    out << "[\n";
    for (std::size_t i = 0; i < geo.elements.size(); ++i) {
      const auto& sp = spec.sensors[i];
      const auto gid = geo.elements[i]->surface().geometryId();
      out << std::format(
          "  {{\"sensor_id\": {}, \"name\": \"{}\", \"layer\": {}, \"module\": {}, \"geometry_id\": {}, "
          "\"volume\": {}, \"layer_id\": {}, \"sensitive\": {}}}{}\n",
          sp.sensorId, sp.name, sp.layer, sp.module, gid.value(), gid.volume(), gid.layer(), gid.sensitive(),
          i + 1 < geo.elements.size() ? "," : "");
    }
    out << "]\n";
    std::cout << "wrote " << argv[3] << "\n";
  }

  std::cout << (nFail == 0 ? "ALL CHECKS PASSED" : std::format("{} CHECKS FAILED", nFail)) << "\n";
  return nFail == 0 ? 0 : 1;
}
