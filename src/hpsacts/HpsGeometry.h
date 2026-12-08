#pragma once
// HPS SVT -> ACTS Gen3 (Blueprint) tracking geometry, built from the JSON written by
// hps-java org.hps.recon.tracking.acts.SvtGeometryExportDriver (format_version 2).
//
// Layout: one CuboidContainer stacked along z (beam). Every (layer, half) of the SVT
// is a plane layer volume containing its 1 or 2 sensors. Top and bottom sensors of
// one hps layer sit at different z and interleave with the next layer, so they are
// separate volumes; the Java tests check that the (layer, half) z intervals are disjoint.
//
// Frame: HPS detector frame (z ~ beam, y up), mm. Sensor surfaces: local x = u
// (measured), local y = v (along the strip), normal = w.
#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Geometry/TrackingGeometry.hpp>
#include <Acts/Material/Material.hpp>
#include <Acts/Surfaces/PlaneSurface.hpp>
#include <Acts/Surfaces/SurfacePlacementBase.hpp>
#include <Acts/Utilities/Logger.hpp>

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace hpsacts {

struct MaterialSpec {
  std::string name;
  double density = 0;  // g/cm3
  double x0 = 0;       // mm
  double l0 = 0;       // mm
  double ar = 0;       // g/mol
  double z = 0;
  Acts::Material toActs() const;
};

struct SlabSpec {
  std::string volume;
  std::string material;
  double thickness = 0;     // along w, mm
  Acts::Vector3 center{};   // sensor frame
  double halfU = 0, halfV = 0;
};

struct SensorSpec {
  std::string name;
  std::int64_t sensorId = 0;
  int layer = 0;
  int module = 0;
  int millepedeId = 0;
  bool top = false;
  bool axial = false;
  bool thin = false;
  std::string side;
  Acts::Vector3 translation{};
  Acts::RotationMatrix3 rotation = Acts::RotationMatrix3::Identity();  // columns u, v, w
  Acts::Vector3 halfLengths{};       // physical silicon box (u, v, w)
  Acts::Vector3 center{};            // physical box centre in the sensor frame
  Acts::Vector2 activeHalfLengths{};
  Acts::Vector3 activeCenter{};
  std::vector<SlabSpec> slabs;
  double readoutPitch = 0;
  int nReadoutStrips = 0;

  Acts::Transform3 transform() const;
};

struct VolumeSpec {
  std::string name, material, shape;
  std::vector<double> dimensions;
  Acts::Vector3 translation{};
  Acts::RotationMatrix3 rotation = Acts::RotationMatrix3::Identity();
};

struct SvtSpec {
  int formatVersion = 0;
  std::string detector;
  std::string alignmentSource;
  std::map<std::string, MaterialSpec> materials;
  std::vector<VolumeSpec> motherVolumes;
  std::vector<VolumeSpec> passiveVolumes;
  std::vector<SensorSpec> sensors;
};

/// Parse the exporter JSON. Throws std::runtime_error on a format it does not understand.
SvtSpec readSvtJson(const std::string& path);

/// One SVT sensor: owns the transform and its sensitive PlaneSurface.
class HpsSensorElement final : public Acts::SurfacePlacementBase {
 public:
  HpsSensorElement(const SensorSpec& spec, std::shared_ptr<const Acts::PlanarBounds> bounds,
                   std::shared_ptr<const Acts::ISurfaceMaterial> material, double thickness);

  const Acts::Transform3& localToGlobalTransform(const Acts::GeometryContext& gctx) const override;
  const Acts::Surface& surface() const override { return *m_surface; }
  Acts::Surface& surface() override { return *m_surface; }
  bool isSensitive() const override { return true; }

  const SensorSpec& spec() const { return m_spec; }
  std::shared_ptr<Acts::Surface> surfacePtr() const { return m_surface; }

 private:
  SensorSpec m_spec;
  Acts::Transform3 m_transform;
  std::shared_ptr<Acts::PlaneSurface> m_surface;
};

struct BuildOptions {
  /// Surface bounds: true = physical silicon box, false = active area only
  bool physicalBounds = true;
  /// Layer envelopes [mm]: along z (keep below half the smallest gap between layer halves) and x/y
  double envelopeZ = 0.2;
  double envelopeXY = 1.0;
  /// World envelope around the SVT stack [mm]
  double worldEnvelope = 10.0;
  /// Start of the tracking geometry along z [mm]; must be upstream of the target (z ~ 0)
  double upstreamZ = -50.0;
};

struct HpsTrackingGeometry {
  SvtSpec spec;
  std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry;
  std::vector<std::shared_ptr<HpsSensorElement>> elements;  // same order as spec.sensors
  /// geometry id (value) -> index into elements
  std::map<std::uint64_t, std::size_t> byGeometryId;
};

/// Build the Gen3 tracking geometry from a parsed spec.
HpsTrackingGeometry buildTrackingGeometry(SvtSpec spec, const Acts::GeometryContext& gctx,
                                          const BuildOptions& opt = {},
                                          const Acts::Logger& logger = Acts::getDummyLogger());

/// Homogeneous material slab of a sensor (all its slabs combined into one along w).
Acts::MaterialSlab sensorMaterialSlab(const SvtSpec& spec, const SensorSpec& sensor);

}  // namespace hpsacts
