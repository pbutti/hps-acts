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

HpsTrackingGeometry buildTrackingGeometry(SvtSpec spec, const Acts::GeometryContext& gctx, const BuildOptions& opt,
                                          const Acts::Logger& logger) {
  HpsTrackingGeometry out;

  // --- sensors
  for (const auto& s : spec.sensors) {
    const double hu = opt.physicalBounds ? s.halfLengths.x() : s.activeHalfLengths.x();
    const double hv = opt.physicalBounds ? s.halfLengths.y() : s.activeHalfLengths.y();
    const Acts::Vector2 c = opt.physicalBounds ? Acts::Vector2(s.center.x(), s.center.y())
                                               : Acts::Vector2(s.activeCenter.x(), s.activeCenter.y());
    auto bounds = std::make_shared<Acts::RectangleBounds>(Acts::Vector2(c.x() - hu, c.y() - hv),
                                                          Acts::Vector2(c.x() + hu, c.y() + hv));
    auto material = std::make_shared<Acts::HomogeneousSurfaceMaterial>(sensorMaterialSlab(spec, s));
    out.elements.push_back(std::make_shared<HpsSensorElement>(s, bounds, material, 2 * s.halfLengths.z()));
  }

  // --- group sensors by (layer, half) and order the groups along z
  struct Group {
    std::string name;
    double zmin = std::numeric_limits<double>::max();
    double zmax = std::numeric_limits<double>::lowest();
    std::vector<std::shared_ptr<Acts::Surface>> surfaces;
  };
  std::map<std::pair<int, bool>, Group> groups;
  // common x/y window of all layer volumes (the z stack needs aligned volumes)
  double xmin = std::numeric_limits<double>::max(), xmax = std::numeric_limits<double>::lowest();
  double ymin = xmin, ymax = xmax;
  for (std::size_t i = 0; i < spec.sensors.size(); ++i) {
    const auto& s = spec.sensors[i];
    auto& g = groups[{s.layer, s.top}];
    g.name = std::format("L{:02d}{}", s.layer, s.top ? "t" : "b");
    for (double a : {-1., 1.})
      for (double b : {-1., 1.})
        for (double c : {-1., 1.}) {
          const Acts::Vector3 local = s.center + Acts::Vector3(a * s.halfLengths.x(), b * s.halfLengths.y(),
                                                               c * s.halfLengths.z());
          const Acts::Vector3 p = s.transform() * local;
          g.zmin = std::min(g.zmin, p.z());
          g.zmax = std::max(g.zmax, p.z());
          xmin = std::min(xmin, p.x());
          xmax = std::max(xmax, p.x());
          ymin = std::min(ymin, p.y());
          ymax = std::max(ymax, p.y());
        }
    g.surfaces.push_back(out.elements[i]->surfacePtr());
  }
  std::vector<Group> ordered;
  for (auto& [key, g] : groups) ordered.push_back(std::move(g));
  std::ranges::sort(ordered, {}, &Group::zmin);
  for (std::size_t i = 1; i < ordered.size(); ++i) {
    const double gap = ordered[i].zmin - ordered[i - 1].zmax;
    if (gap < 2 * opt.envelopeZ) {
      throw std::runtime_error(std::format("layer halves {} and {} are {:.3f} mm apart in z, less than twice the "
                                           "z envelope ({} mm)",
                                           ordered[i - 1].name, ordered[i].name, gap, opt.envelopeZ));
    }
  }
  const double xc = 0.5 * (xmin + xmax), yc = 0.5 * (ymin + ymax);
  const double hx = 0.5 * (xmax - xmin) + opt.envelopeXY, hy = 0.5 * (ymax - ymin) + opt.envelopeXY;

  // --- blueprint: world envelope / cuboid stack along z / one static volume per (layer, half)
  Acts::Blueprint::Config cfg;
  cfg.envelope = Acts::ExtentEnvelope(Acts::Envelope{opt.worldEnvelope, opt.worldEnvelope});
  Acts::Blueprint root{cfg};
  auto& stack = root.addCuboidContainer("SVT", Acts::AxisDirection::AxisZ);
  // upstream volume so that the target / beam spot is inside the tracking geometry
  {
    const double z0 = opt.upstreamZ, z1 = ordered.front().zmin - opt.envelopeZ;
    if (z1 <= z0) throw std::runtime_error("upstreamZ must be upstream of the first layer");
    Acts::Transform3 t = Acts::Transform3::Identity();
    t.translation() = Acts::Vector3(xc, yc, 0.5 * (z0 + z1));
    stack.addStaticVolume(t, std::make_shared<Acts::CuboidVolumeBounds>(hx, hy, 0.5 * (z1 - z0)), "Upstream");
  }
  for (auto& g : ordered) {
    const double z0 = g.zmin - opt.envelopeZ, z1 = g.zmax + opt.envelopeZ;
    Acts::Transform3 t = Acts::Transform3::Identity();
    t.translation() = Acts::Vector3(xc, yc, 0.5 * (z0 + z1));
    auto vol = std::make_unique<Acts::TrackingVolume>(
        t, std::make_shared<Acts::CuboidVolumeBounds>(hx, hy, 0.5 * (z1 - z0)), g.name);
    for (const auto& s : g.surfaces) vol->addSurface(s);
    stack.addStaticVolume(std::move(vol));
  }
  out.trackingGeometry = root.construct({}, gctx, logger);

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
