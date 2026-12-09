#pragma once
// sensorId -> (surface, geometry id) lookup used by HpsMeasurementMapper.
//
// Kept separate from HpsTrackingGeometry on purpose: the mapper only needs a surface per sensor
// id, so it can run on a full tracking geometry or on standalone sensor surfaces (tests, or
// geometries the tracking-geometry builder cannot build yet).
#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Geometry/GeometryIdentifier.hpp>
#include <Acts/Surfaces/Surface.hpp>

#include <cstdint>
#include <memory>
#include <optional>
#include <unordered_map>
#include <vector>

namespace hpsacts {

struct SvtSpec;
struct SensorSpec;
struct HpsTrackingGeometry;

/// Axis-aligned rectangle in surface-local (loc0 = u, loc1 = v) coordinates.
struct LocalRectangle {
  Acts::Vector2 min{0, 0};
  Acts::Vector2 max{0, 0};
  /// inside with an absolute tolerance on each side (tolerance >= 0)
  bool inside(const Acts::Vector2& p, double tolerance = 0) const {
    return p.x() >= min.x() - tolerance && p.x() <= max.x() + tolerance && p.y() >= min.y() - tolerance &&
           p.y() <= max.y() + tolerance;
  }
};

struct SensorEntry {
  std::int64_t sensorId = 0;
  const Acts::Surface* surface = nullptr;
  Acts::GeometryIdentifier geoId{};
  /// active (strip) area of the sensor in local coordinates, if known
  std::optional<LocalRectangle> activeArea;
};

class SensorLookup {
 public:
  /// Register a sensor. `keepAlive` (optional) owns whatever keeps `surface` alive.
  /// Throws std::invalid_argument on a duplicate sensor id or a null surface.
  void add(SensorEntry entry, std::shared_ptr<const void> keepAlive = nullptr);

  /// nullptr if the sensor id is unknown
  const SensorEntry* find(std::int64_t sensorId) const {
    auto it = m_index.find(sensorId);
    return it == m_index.end() ? nullptr : &m_entries[it->second];
  }
  std::size_t size() const { return m_entries.size(); }

  /// Rotation detector frame -> global frame of the surfaces. Set by the builders
  /// (detToFrame(tg.frame) / detToFrame(spec.frame)); HpsMeasurementMapper uses it unless its
  /// Config overrides it. Identity for a hand-filled lookup unless set.
  const Acts::RotationMatrix3& detToGlobal() const { return m_detToGlobal; }
  void setDetToGlobal(const Acts::RotationMatrix3& r) { m_detToGlobal = r; }
  const std::vector<SensorEntry>& entries() const { return m_entries; }

  /// From a built tracking geometry: surfaces and geometry ids of its sensor elements (looked up with
  /// tg.findBySensorId), detToGlobal = detToFrame(tg.frame).
  static SensorLookup fromTrackingGeometry(const HpsTrackingGeometry& tg);

  struct StandaloneOptions {
    /// surface bounds: true = physical silicon box, false = active area (as BuildOptions)
    bool physicalBounds = true;
    /// geometry ids: GeometryIdentifier().withVolume(volume).withSensitive(i + 1) for sensor i
    /// of the spec; 0 = leave every geometry id at 0
    Acts::GeometryIdentifier::Value volume = 1;
  };
  /// Standalone sensor surfaces (no tracking geometry), placed with the spec's transforms in the
  /// spec's frame; detToGlobal = detToFrame(spec.frame). The lookup owns the elements.
  static SensorLookup fromSpec(const SvtSpec& spec, const StandaloneOptions& opt);
  static SensorLookup fromSpec(const SvtSpec& spec) { return fromSpec(spec, StandaloneOptions{}); }

  /// The global rotation Q with surface rotation = Q * (rotation of the same sensor in `spec`),
  /// e.g. spec = readSvtJson(...) (detector frame) gives the detector -> surface-frame rotation to
  /// use as HpsMeasurementMapper::Config::detToGlobal. nullopt if a sensor of the lookup is not in
  /// the spec or the sensors disagree by more than `tolerance` (Frobenius norm).
  std::optional<Acts::RotationMatrix3> frameRotation(const SvtSpec& spec, const Acts::GeometryContext& gctx,
                                                    double tolerance = 1e-9) const;

  /// Active area of a sensor spec in local coordinates.
  static LocalRectangle activeArea(const SensorSpec& s);

 private:
  std::vector<SensorEntry> m_entries;
  std::unordered_map<std::int64_t, std::size_t> m_index;
  std::vector<std::shared_ptr<const void>> m_keepAlive;
  Acts::RotationMatrix3 m_detToGlobal = Acts::RotationMatrix3::Identity();
};

}  // namespace hpsacts
