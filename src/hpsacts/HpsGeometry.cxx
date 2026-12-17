#include "hpsacts/HpsGeometry.h"

#include <Acts/Definitions/Units.hpp>
#include <Acts/Geometry/Blueprint.hpp>
#include <Acts/Geometry/BlueprintOptions.hpp>
#include <Acts/Geometry/ContainerBlueprintNode.hpp>
#include <Acts/Geometry/Extent.hpp>
#include <Acts/Geometry/CuboidVolumeBounds.hpp>
#include <Acts/Geometry/StaticBlueprintNode.hpp>
#include <Acts/Geometry/TrackingVolume.hpp>
#include <Acts/Material/HomogeneousSurfaceMaterial.hpp>
#include <Acts/Material/MaterialSlab.hpp>
#include <Acts/Surfaces/RectangleBounds.hpp>
#include <Acts/Utilities/AxisDefinitions.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <format>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <tuple>

namespace hpsacts {

using json = nlohmann::json;
using namespace Acts::UnitLiterals;

namespace {

Acts::Vector3 vec3(const json& j) {
  if (!j.is_array() || j.size() != 3) throw std::runtime_error("expected a 3-vector, got " + j.dump());
  return {j[0].get<double>(), j[1].get<double>(), j[2].get<double>()};
}

Acts::RotationMatrix3 columns(const Acts::Vector3& a, const Acts::Vector3& b, const Acts::Vector3& c) {
  Acts::RotationMatrix3 r;
  r.col(0) = a;
  r.col(1) = b;
  r.col(2) = c;
  return r;
}

VolumeSpec readVolume(const json& j) {
  VolumeSpec v;
  v.name = j.at("name");
  v.material = j.at("material");
  v.shape = j.at("shape");
  v.dimensions = j.at("dimensions").get<std::vector<double>>();
  v.translation = vec3(j.at("translation"));
  v.rotation = columns(vec3(j.at("x")), vec3(j.at("y")), vec3(j.at("z")));
  return v;
}

}  // namespace

Acts::Material MaterialSpec::toActs() const {
  return Acts::Material::fromMassDensity(x0 * 1_mm, l0 * 1_mm, ar, z, density * 1_g / 1_cm3);
}

Acts::Transform3 SensorSpec::transform() const {
  Acts::Transform3 t = Acts::Transform3::Identity();
  t.linear() = rotation;
  t.translation() = translation;
  return t;
}

SvtSpec readSvtJson(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  json j = json::parse(in);
  SvtSpec s;
  s.formatVersion = j.at("format_version");
  if (s.formatVersion != 2) {
    throw std::runtime_error(std::format("{}: format_version {} not supported (need 2)", path, s.formatVersion));
  }
  if (j.at("units").at("length") != "mm") throw std::runtime_error(path + ": lengths must be in mm");
  s.detector = j.at("detector");
  s.alignmentSource = j.at("alignment_source");
  for (const auto& [name, m] : j.at("materials").items()) {
    MaterialSpec ms;
    ms.name = name;
    ms.density = m.at("density");
    ms.x0 = m.at("x0");
    ms.l0 = m.at("l0");
    ms.ar = m.at("ar");
    ms.z = m.at("z");
    s.materials[name] = ms;
  }
  for (const auto& v : j.at("mother_volumes")) s.motherVolumes.push_back(readVolume(v));
  for (const auto& v : j.at("passive_volumes")) s.passiveVolumes.push_back(readVolume(v));
  for (const auto& js : j.at("sensors")) {
    SensorSpec x;
    x.name = js.at("name");
    x.sensorId = js.at("sensor_id");
    x.layer = js.at("layer");
    x.module = js.at("module");
    x.millepedeId = js.at("millepede_id");
    x.top = js.at("top");
    x.axial = js.at("axial");
    x.thin = js.at("thin");
    x.side = js.at("side");
    x.translation = vec3(js.at("translation"));
    x.rotation = columns(vec3(js.at("u")), vec3(js.at("v")), vec3(js.at("w")));
    x.halfLengths = vec3(js.at("half_lengths"));
    x.center = vec3(js.at("center"));
    const auto& a = js.at("active_half_lengths");
    x.activeHalfLengths = {a.at(0).get<double>(), a.at(1).get<double>()};
    x.activeCenter = vec3(js.at("active_center"));
    for (const auto& jl : js.at("material_slabs")) {
      SlabSpec sl;
      sl.volume = jl.at("volume");
      sl.material = jl.at("material");
      sl.thickness = jl.at("thickness");
      sl.center = vec3(jl.at("center"));
      sl.halfU = jl.at("half_u");
      sl.halfV = jl.at("half_v");
      if (!s.materials.contains(sl.material)) {
        throw std::runtime_error(x.name + ": material " + sl.material + " not in the material table");
      }
      x.slabs.push_back(sl);
    }
    x.readoutPitch = js.at("readout_pitch");
    x.nReadoutStrips = js.at("n_readout_strips");
    // the rotation must be a proper rotation
    const double err = (x.rotation.transpose() * x.rotation - Acts::RotationMatrix3::Identity()).norm();
    if (err > 1e-9 || x.rotation.determinant() < 0) {
      throw std::runtime_error(x.name + ": u, v, w are not a right-handed orthonormal frame");
    }
    s.sensors.push_back(std::move(x));
  }
  return s;
}

SvtSpec toFrame(SvtSpec spec, Frame frame) {
  const Acts::RotationMatrix3 q = detToFrame(frame) * detToFrame(spec.frame).transpose();
  for (auto& s : spec.sensors) {
    s.translation = q * s.translation;
    s.rotation = q * s.rotation;
  }
  for (auto* vols : {&spec.motherVolumes, &spec.passiveVolumes}) {
    for (auto& v : *vols) {
      v.translation = q * v.translation;
      v.rotation = q * v.rotation;
    }
  }
  spec.frame = frame;
  return spec;
}

Acts::MaterialSlab sensorMaterialSlab(const SvtSpec& spec, const SensorSpec& sensor) {
  std::vector<Acts::MaterialSlab> layers;
  for (const auto& sl : sensor.slabs) {
    layers.emplace_back(spec.materials.at(sl.material).toActs(), sl.thickness * 1_mm);
  }
  if (layers.empty()) throw std::runtime_error(sensor.name + ": no material slabs");
  return layers.size() == 1 ? layers.front() : Acts::MaterialSlab::combineLayers(layers);
}

HpsSensorElement::HpsSensorElement(const SensorSpec& spec, std::shared_ptr<const Acts::PlanarBounds> bounds,
                                   std::shared_ptr<const Acts::ISurfaceMaterial> material, double thickness)
    : m_spec(spec), m_transform(spec.transform()) {
  m_surface = Acts::Surface::makeShared<Acts::PlaneSurface>(std::move(bounds), *this);
  m_surface->assignSurfaceMaterial(std::move(material));
  m_surface->assignThickness(thickness);
}

const Acts::Transform3& HpsSensorElement::localToGlobalTransform(const Acts::GeometryContext& /*gctx*/) const {
  // Alignment (contextual transforms) can be added here later.
  return m_transform;
}

HpsTrackingGeometry buildTrackingGeometry(SvtSpec specIn, const Acts::GeometryContext& gctx, const BuildOptions& opt,
                                          const Acts::Logger& logger) {
  HpsTrackingGeometry out;
  out.frame = opt.frame;
  // the only place where the global frame enters: everything below is frame agnostic
  SvtSpec spec = toFrame(std::move(specIn), opt.frame);
  const int ib = beamAxisIndex(opt.frame);  // beam axis
  const int it1 = (ib + 1) % 3, it2 = (ib + 2) % 3;  // transverse axes
  const auto stackAxis = opt.frame == Frame::Tracking ? Acts::AxisDirection::AxisX : Acts::AxisDirection::AxisZ;

  // --- sensors
  for (const auto& s : spec.sensors) {
    const double hu = opt.physicalBounds ? s.halfLengths.x() : s.activeHalfLengths.x();
    const double hv = opt.physicalBounds ? s.halfLengths.y() : s.activeHalfLengths.y();
    const Acts::Vector2 c = opt.physicalBounds ? Acts::Vector2(s.center.x(), s.center.y())
                                               : Acts::Vector2(s.activeCenter.x(), s.activeCenter.y());
    auto bounds = std::make_shared<Acts::RectangleBounds>(Acts::Vector2(c.x() - hu, c.y() - hv),
                                                          Acts::Vector2(c.x() + hu, c.y() + hv));
    auto material =
        std::make_shared<Acts::HomogeneousSurfaceMaterial>(sensorMaterialSlab(spec, s), kSensorMaterialSplitFactor);
    out.elements.push_back(std::make_shared<HpsSensorElement>(s, bounds, material, 2 * s.halfLengths.z()));
  }
  for (std::size_t i = 0; i < spec.sensors.size(); ++i) {
    if (!out.bySensorId.emplace(spec.sensors[i].sensorId, i).second) {
      throw std::runtime_error(std::format("duplicate sensor_id {} ({})", spec.sensors[i].sensorId,
                                           spec.sensors[i].name));
    }
  }

  // --- group sensors by module layer (sensor layers 2k-1, 2k; top and bottom; all modules)
  std::map<int, ModuleLayerInfo> groups;
  // common transverse window of all volumes (the stack needs volumes aligned in the transverse plane)
  Acts::Vector3 lo = Acts::Vector3::Constant(std::numeric_limits<double>::max());
  Acts::Vector3 hi = Acts::Vector3::Constant(std::numeric_limits<double>::lowest());
  for (std::size_t i = 0; i < spec.sensors.size(); ++i) {
    const auto& s = spec.sensors[i];
    auto [git, isNew] = groups.try_emplace(s.moduleLayer());
    auto& g = git->second;
    if (isNew) {
      g.moduleLayer = s.moduleLayer();
      g.name = std::format("L{}", g.moduleLayer);
      g.sensorMin = std::numeric_limits<double>::max();
      g.sensorMax = std::numeric_limits<double>::lowest();
    }
    for (double a : {-1., 1.})
      for (double b : {-1., 1.})
        for (double c : {-1., 1.}) {
          const Acts::Vector3 local = s.center + Acts::Vector3(a * s.halfLengths.x(), b * s.halfLengths.y(),
                                                               c * s.halfLengths.z());
          const Acts::Vector3 p = s.transform() * local;
          g.sensorMin = std::min(g.sensorMin, p[ib]);
          g.sensorMax = std::max(g.sensorMax, p[ib]);
          lo = lo.cwiseMin(p);
          hi = hi.cwiseMax(p);
        }
    g.sensors.push_back(i);
  }
  std::vector<ModuleLayerInfo> ordered;
  for (auto& [key, g] : groups) {
    // deterministic surface order -> stable sensitive ids: top first, then sensor layer, then module
    std::ranges::sort(g.sensors, [&](std::size_t a, std::size_t b) {
      const auto& sa = spec.sensors[a];
      const auto& sb = spec.sensors[b];
      return std::tuple(!sa.top, sa.layer, sa.module) < std::tuple(!sb.top, sb.layer, sb.module);
    });
    g.volumeMin = g.sensorMin - opt.envelopeBeam;
    g.volumeMax = g.sensorMax + opt.envelopeBeam;
    ordered.push_back(std::move(g));
  }
  std::ranges::sort(ordered, {}, &ModuleLayerInfo::sensorMin);
  for (std::size_t i = 1; i < ordered.size(); ++i) {
    const double gap = ordered[i].sensorMin - ordered[i - 1].sensorMax;
    if (gap < 2 * opt.envelopeBeam) {
      throw std::runtime_error(std::format(
          "module layers {} and {} are {:.3f} mm apart along the beam (sensors {} [{:.3f}, {:.3f}] and {} "
          "[{:.3f}, {:.3f}] mm), less than twice BuildOptions::envelopeBeam ({} mm): the volumes would overlap",
          ordered[i - 1].name, ordered[i].name, gap, ordered[i - 1].name, ordered[i - 1].sensorMin,
          ordered[i - 1].sensorMax, ordered[i].name, ordered[i].sensorMin, ordered[i].sensorMax, opt.envelopeBeam));
    }
  }
  const double c1 = 0.5 * (lo[it1] + hi[it1]), c2 = 0.5 * (lo[it2] + hi[it2]);
  const double h1 = 0.5 * (hi[it1] - lo[it1]) + opt.envelopeTransverse;
  const double h2 = 0.5 * (hi[it2] - lo[it2]) + opt.envelopeTransverse;
  // placement and bounds of a volume spanning [b0, b1] along the beam
  auto placement = [&](double b0, double b1) {
    Acts::Vector3 centre, half;
    centre[ib] = 0.5 * (b0 + b1);
    centre[it1] = c1;
    centre[it2] = c2;
    half[ib] = 0.5 * (b1 - b0);
    half[it1] = h1;
    half[it2] = h2;
    Acts::Transform3 t = Acts::Transform3::Identity();
    t.translation() = centre;
    return std::pair(t, std::make_shared<Acts::CuboidVolumeBounds>(half.x(), half.y(), half.z()));
  };

  // --- blueprint: world envelope / cuboid stack along the beam / upstream + one static volume per module layer
  Acts::Blueprint::Config cfg;
  cfg.envelope = Acts::ExtentEnvelope(Acts::Envelope{opt.worldEnvelope, opt.worldEnvelope});
  Acts::Blueprint root{cfg};
  auto& stack = root.addCuboidContainer("SVT", stackAxis);
  // upstream volume so that the target / beam spot is inside the tracking geometry
  {
    const double b0 = opt.upstreamStart, b1 = ordered.front().volumeMin;
    if (b1 <= b0) {
      throw std::runtime_error(std::format("BuildOptions::upstreamStart ({} mm) must be upstream of the first "
                                           "module-layer volume (starts at {:.3f} mm)",
                                           b0, b1));
    }
    auto [t, bounds] = placement(b0, b1);
    stack.addStaticVolume(t, bounds, "Upstream");
  }
  std::vector<Acts::TrackingVolume*> volumes;
  for (auto& g : ordered) {
    auto [t, bounds] = placement(g.volumeMin, g.volumeMax);
    auto vol = std::make_unique<Acts::TrackingVolume>(t, bounds, g.name);
    for (std::size_t i : g.sensors) vol->addSurface(out.elements[i]->surfacePtr());
    volumes.push_back(vol.get());
    stack.addStaticVolume(std::move(vol));
  }
  out.trackingGeometry = root.construct({}, gctx, logger);
  // the stack (default attachment strategy: Midpoint) expands neighbouring volumes to meet halfway
  // across each gap: record the extents actually built
  for (std::size_t i = 0; i < ordered.size(); ++i) {
    auto& g = ordered[i];
    g.volume = volumes[i];
    const auto& vb = dynamic_cast<const Acts::CuboidVolumeBounds&>(g.volume->volumeBounds());
    const double mid = g.volume->localToGlobalTransform(gctx).translation()[ib];
    const double half = vb.get(static_cast<Acts::CuboidVolumeBounds::BoundValues>(ib));
    g.volumeMin = mid - half;
    g.volumeMax = mid + half;
  }
  out.moduleLayers = std::move(ordered);

  for (std::size_t i = 0; i < out.elements.size(); ++i) {
    out.byGeometryId[out.elements[i]->surface().geometryId().value()] = i;
  }
  if (out.byGeometryId.size() != out.elements.size()) {
    throw std::runtime_error("sensor surfaces do not have unique geometry identifiers");
  }
  out.spec = std::move(spec);
  return out;
}

}  // namespace hpsacts
