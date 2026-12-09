#pragma once
// hps-java SVT strip cluster -> ACTS 1D bound measurement (loc0 = u) on its sensor surface.
// Framework-free (no ActsExamples): the output is a plain struct per cluster.
//
// Math, with R = Config::detToGlobal (detector frame -> global frame of the surfaces):
//   x = R x_det,  C = R C_det R^T
//   (u, v, w) = T^-1 x, T = surface local-to-global transform (u = loc0, v = loc1, w = normal)
//   var(loc0) = a^T C a,  a = local x axis of the surface in global coordinates (T.linear().col(0))
// w is a quality check (cluster off the plane = geometry mismatch); v is diagnostics only.
#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Geometry/GeometryIdentifier.hpp>

#include "hpsacts/HpsSensorLookup.h"

#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace hpsacts {

/// One strip cluster as it comes from hps-java / LCIO (detector frame).
struct StripCluster {
  std::uint64_t cellId = 0;  // of getRawHits()[0]: the cluster's own cellID is 0
  Acts::Vector3 globalPos = Acts::Vector3::Zero();       // detector frame [mm]
  Acts::SquareMatrix3 globalCov = Acts::SquareMatrix3::Zero();  // detector frame [mm^2]
  double time = 0;   // [ns]
  int nStrips = 0;
  std::size_t index = 0;  // position in the input collection
};

/// Quality flags (bit mask).
enum MeasurementFlag : std::uint32_t {
  kFlagNone = 0,
  kFlagUnknownSensor = 1u << 0,   // sensor id not in the lookup
  kFlagOffPlane = 1u << 1,        // |w| > planeTolerance
  kFlagOutsideBounds = 1u << 2,   // (u, v) outside the bounds (+ boundsTolerance)
  kFlagBadVariance = 1u << 3,     // var(loc0) <= 0 or not finite
};
std::string flagsToString(std::uint32_t flags);

struct MappedMeasurement {
  Acts::GeometryIdentifier geoId{};
  std::int64_t sensorId = 0;
  double loc0 = 0;     // u [mm], the measurement
  double varLoc0 = 0;  // [mm^2]
  double loc1 = 0;     // v [mm], along the strip, diagnostics only
  double w = 0;        // out-of-plane distance [mm]
  double time = 0;
  int nStrips = 0;
  std::size_t index = 0;  // StripCluster::index
  std::uint32_t flags = kFlagNone;
  bool ok() const { return flags == kFlagNone; }
};

struct MapperStats {
  std::size_t nInput = 0;
  std::size_t nOutput = 0;   // measurements returned (after the drop policy)
  std::size_t nDropped = 0;
  std::size_t nUnknownSensor = 0;
  std::size_t nOffPlane = 0;
  std::size_t nOutsideBounds = 0;
  std::size_t nBadVariance = 0;
  double maxAbsW = 0;        // over clusters on known sensors
  std::int64_t maxAbsWSensor = 0;
  std::map<std::int64_t, std::size_t> perSensor;  // clusters per (known) sensor id, before dropping

  MapperStats& operator+=(const MapperStats& o);
  std::string summary() const;
};

class HpsMeasurementMapper {
 public:
  enum class BoundsCheck {
    Surface,     // the surface bounds (physical silicon box in HpsGeometry by default)
    ActiveArea,  // the sensor's active area (SensorEntry::activeArea; falls back to Surface)
    None,
  };

  struct Config {
    /// detector frame -> global frame of the surfaces. Unset (default): the lookup's
    /// detToGlobal(), i.e. detToFrame(tg.frame) for a tracking-geometry lookup (det->tracking for
    /// the default build) and detToFrame(spec.frame) for a standalone one.
    std::optional<Acts::RotationMatrix3> detToGlobal;
    /// |w| above this flags the cluster as off-plane [mm]
    double planeTolerance = 0.005;
    /// absolute tolerance added on each side of the bounds [mm]
    double boundsTolerance = 0.0;
    BoundsCheck boundsCheck = BoundsCheck::Surface;
    /// clusters with any of these flags are not returned by mapAll (they are still counted).
    /// Default: unusable ones are dropped, geometry-quality ones are kept with their flag.
    std::uint32_t dropMask = kFlagUnknownSensor | kFlagBadVariance;
  };

  HpsMeasurementMapper(const Config& cfg, std::shared_ptr<const SensorLookup> lookup);

  /// Map one cluster. Always returns a measurement; check flags.
  MappedMeasurement map(const StripCluster& cluster, const Acts::GeometryContext& gctx) const;

  /// Map a collection, apply the drop policy, and accumulate statistics into `stats` (if given).
  std::vector<MappedMeasurement> mapAll(std::span<const StripCluster> clusters, const Acts::GeometryContext& gctx,
                                        MapperStats* stats = nullptr) const;

  const Config& config() const { return m_cfg; }
  /// the rotation actually applied (Config::detToGlobal or the lookup's)
  const Acts::RotationMatrix3& detToGlobal() const { return m_detToGlobal; }
  const SensorLookup& lookup() const { return *m_lookup; }

 private:
  Config m_cfg;
  std::shared_ptr<const SensorLookup> m_lookup;
  Acts::RotationMatrix3 m_detToGlobal;
};

}  // namespace hpsacts
