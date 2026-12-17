#pragma once
// HPS SVT -> ACTS Gen3 (Blueprint) tracking geometry, built from the JSON written by
// hps-java org.hps.recon.tracking.acts.SvtGeometryExportDriver (format_version 2).
//
// Frame: by default the HPS tracking frame (x_trk = z_det, y_trk = x_det, z_trk = y_det, see
// HpsFrame.h); the detector frame of the JSON can be selected for comparisons. The rotation is
// applied once, to the parsed spec (toFrame), before anything is built. Units: mm.
//
// Layout: one CuboidContainer stacked along the beam axis (x in the tracking frame, z in the
// detector frame): an "Upstream" volume from BuildOptions::upstreamStart that contains the target,
// then one static volume per module layer "L1".."L7" (sensor layers 2k-1 and 2k, top and bottom,
// all modules: 4 sensors in L1-L4, 8 in L5-L7). Each starts as the sensors +- envelopeBeam; the
// stack then expands neighbours to meet halfway across each gap, so the volumes are contiguous.
// All volumes share one transverse window. Inside a volume the sensitive surfaces are ordered by
// (top first, sensor layer, module), so the geometry ids are stable and the half can be read back
// from the sensitive index (top = first half).
//
// Sensor surfaces: local x = u (measured), local y = v (along the strip), normal = w. A global
// rotation does not change u, v, w as sensor-local axes, nor the bounds or the material.
#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Geometry/TrackingGeometry.hpp>
#include <Acts/Material/Material.hpp>
#include <Acts/Surfaces/PlaneSurface.hpp>
#include <Acts/Surfaces/SurfacePlacementBase.hpp>
#include <Acts/Utilities/Logger.hpp>

#include "hpsacts/HpsFrame.h"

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

  /// local-to-global transform in the frame of the owning SvtSpec
  Acts::Transform3 transform() const;
  /// module layer 1..7 = sensor layers (2k-1, 2k)
  int moduleLayer() const { return (layer + 1) / 2; }
};

struct VolumeSpec {
  std::string name, material, shape;
  std::vector<double> dimensions;
  Acts::Vector3 translation{};
  Acts::RotationMatrix3 rotation = Acts::RotationMatrix3::Identity();
};

struct SvtSpec {
  /// frame of every placement below (sensor and volume translations/rotations); the JSON is in
  /// the detector frame
  Frame frame = Frame::Detector;
  int formatVersion = 0;
  std::string detector;
  std::string alignmentSource;
  std::map<std::string, MaterialSpec> materials;
  std::vector<VolumeSpec> motherVolumes;
  std::vector<VolumeSpec> passiveVolumes;
  std::vector<SensorSpec> sensors;
};

/// Parse the exporter JSON (detector frame). Throws std::runtime_error on a format it does not understand.
SvtSpec readSvtJson(const std::string& path);

/// The same spec expressed in `frame`: sensor translations t -> Q t, rotations M -> Q M, and the
/// same for the mother/passive volume placements, with Q = detToFrame(frame) detToFrame(spec.frame)^T.
/// Sensor-local quantities (half lengths, centres, active area, slabs) are unchanged.
SvtSpec toFrame(SvtSpec spec, Frame frame);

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
  /// Global frame of the built geometry
  Frame frame = Frame::Tracking;
  /// Surface bounds: true = physical silicon box, false = active area only
  bool physicalBounds = true;
  /// Module-layer volume envelope along the beam, on each side of the sensors [mm]. The smallest
  /// gap between module layers is ~25 mm (2021 detectors), so 5 mm leaves >= 14 mm between volumes
  /// and room for alignment shifts of a few mm.
  double envelopeBeam = 5.0;
  /// Envelope of the common transverse window around all sensors [mm]
  double envelopeTransverse = 5.0;
  /// World envelope around the SVT stack [mm]
  double worldEnvelope = 10.0;
  /// Start of the tracking geometry along the beam [mm]; must be upstream of the target (z_det ~ 0)
  double upstreamStart = -50.0;
};

/// One module-layer volume of the built geometry.
struct ModuleLayerInfo {
  int moduleLayer = 0;                 // 1..7
  std::string name;                    // "L1".."L7"
  std::vector<std::size_t> sensors;    // indices into elements, in surface (geometry id) order
  double sensorMin = 0, sensorMax = 0; // beam-axis extent of the sensor boxes [mm]
  /// beam-axis extent of the built volume [mm]: sensors +- BuildOptions::envelopeBeam, then expanded
  /// by the CuboidContainer (Midpoint attachment) to meet the neighbouring volume halfway across the gap
  double volumeMin = 0, volumeMax = 0;
  const Acts::TrackingVolume* volume = nullptr;
};

struct HpsTrackingGeometry {
  /// the parsed JSON expressed in `frame` (see toFrame)
  SvtSpec spec;
  Frame frame = Frame::Tracking;
  std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry;
  std::vector<std::shared_ptr<HpsSensorElement>> elements;  // same order as spec.sensors
  /// geometry id (value) -> index into elements
  std::map<std::uint64_t, std::size_t> byGeometryId;
  /// hps sensor id (JSON "sensor_id", the id hps-java gives the sensor) -> index into elements
  std::map<std::int64_t, std::size_t> bySensorId;
  /// module-layer volumes ordered along the beam
  std::vector<ModuleLayerInfo> moduleLayers;

  /// Element of a sensor id, nullptr if unknown.
  const HpsSensorElement* findBySensorId(std::int64_t sensorId) const {
    auto it = bySensorId.find(sensorId);
    return it == bySensorId.end() ? nullptr : elements[it->second].get();
  }
  /// Element of a geometry id, nullptr if unknown.
  const HpsSensorElement* findByGeometryId(std::uint64_t geometryId) const {
    auto it = byGeometryId.find(geometryId);
    return it == byGeometryId.end() ? nullptr : elements[it->second].get();
  }
};

/// Build the Gen3 tracking geometry from a parsed spec (in any frame; it is converted to opt.frame).
HpsTrackingGeometry buildTrackingGeometry(SvtSpec spec, const Acts::GeometryContext& gctx,
                                          const BuildOptions& opt = {},
                                          const Acts::Logger& logger = Acts::getDummyLogger());

/// Homogeneous material slab of a sensor (all its slabs combined into one along w).
Acts::MaterialSlab sensorMaterialSlab(const SvtSpec& spec, const SensorSpec& sensor);

/// Pre/post split of each sensor's surface material (Acts::ISurfaceMaterial::factor). 1: the whole slab is applied
/// when the track LEAVES the sensor going forward (KalmanFitter PostUpdate; PreUpdate gets nothing) and when it
/// arrives going backward. This is hps-java's convention (a site state is the state before its own sensor's
/// scattering) and puts the first sensor's scattering into the smoothed first state and the perigee covariance.
/// It equals the ACTS default and is passed explicitly so that the fit convention does not depend on that default:
/// 0 drops the first sensor's scattering from the perigee covariance (theta pull rms 1.40 -> 1.92).
/// See docs/material_noise_preupdate_postupdate.md; guarded by test_java_propagation (m2_material_split).
inline constexpr double kSensorMaterialSplitFactor = 1.0;

}  // namespace hpsacts
