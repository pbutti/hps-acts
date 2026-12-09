#include "hpsacts/HpsMeasurementMapper.h"

#include "hpsacts/HpsCellId.h"

#include <Acts/Surfaces/BoundaryTolerance.hpp>

#include <cmath>
#include <format>
#include <stdexcept>

namespace hpsacts {

std::string flagsToString(std::uint32_t flags) {
  if (flags == kFlagNone) return "ok";
  std::string s;
  auto add = [&](std::uint32_t bit, const char* name) {
    if (flags & bit) s += (s.empty() ? "" : "|") + std::string(name);
  };
  add(kFlagUnknownSensor, "unknown-sensor");
  add(kFlagOffPlane, "off-plane");
  add(kFlagOutsideBounds, "outside-bounds");
  add(kFlagBadVariance, "bad-variance");
  return s;
}

MapperStats& MapperStats::operator+=(const MapperStats& o) {
  nInput += o.nInput;
  nOutput += o.nOutput;
  nDropped += o.nDropped;
  nUnknownSensor += o.nUnknownSensor;
  nOffPlane += o.nOffPlane;
  nOutsideBounds += o.nOutsideBounds;
  nBadVariance += o.nBadVariance;
  if (o.maxAbsW > maxAbsW) {
    maxAbsW = o.maxAbsW;
    maxAbsWSensor = o.maxAbsWSensor;
  }
  for (const auto& [id, n] : o.perSensor) perSensor[id] += n;
  return *this;
}

std::string MapperStats::summary() const {
  return std::format(
      "input {}  output {}  dropped {}  unknown-sensor {}  off-plane {}  outside-bounds {}  bad-variance {}  "
      "max|w| {:.3g} mm (sensor {})  sensors hit {}",
      nInput, nOutput, nDropped, nUnknownSensor, nOffPlane, nOutsideBounds, nBadVariance, maxAbsW, maxAbsWSensor,
      perSensor.size());
}

HpsMeasurementMapper::HpsMeasurementMapper(const Config& cfg, std::shared_ptr<const SensorLookup> lookup)
    : m_cfg(cfg), m_lookup(std::move(lookup)) {
  if (!m_lookup) throw std::invalid_argument("HpsMeasurementMapper: null sensor lookup");
  m_detToGlobal = m_cfg.detToGlobal.value_or(m_lookup->detToGlobal());
  const double err = (m_detToGlobal * m_detToGlobal.transpose() - Acts::RotationMatrix3::Identity()).norm();
  if (err > 1e-9 || m_detToGlobal.determinant() < 0) {
    throw std::invalid_argument("HpsMeasurementMapper: detToGlobal is not a proper rotation");
  }
  if (!(m_cfg.planeTolerance >= 0) || !(m_cfg.boundsTolerance >= 0)) {
    throw std::invalid_argument("HpsMeasurementMapper: tolerances must be >= 0");
  }
}

MappedMeasurement HpsMeasurementMapper::map(const StripCluster& c, const Acts::GeometryContext& gctx) const {
  MappedMeasurement m;
  m.sensorId = sensorIdFromCellId(c.cellId);
  m.time = c.time;
  m.nStrips = c.nStrips;
  m.index = c.index;

  const SensorEntry* e = m_lookup->find(m.sensorId);
  if (e == nullptr) {
    m.flags |= kFlagUnknownSensor;
    return m;
  }
  m.geoId = e->geoId;

  // detector frame -> global frame of the surfaces
  const Acts::RotationMatrix3& r = m_detToGlobal;
  const Acts::Vector3 x = r * c.globalPos;
  const Acts::SquareMatrix3 cov = r * c.globalCov * r.transpose();

  // global -> surface local (u, v, w)
  const Acts::Transform3& t = e->surface->localToGlobalTransform(gctx);
  const Acts::Vector3 local = t.inverse() * x;
  m.loc0 = local.x();
  m.loc1 = local.y();
  m.w = local.z();

  const Acts::Vector3 uAxis = t.linear().col(0);
  m.varLoc0 = uAxis.dot(cov * uAxis);

  if (std::abs(m.w) > m_cfg.planeTolerance) m.flags |= kFlagOffPlane;
  if (!(m.varLoc0 > 0) || !std::isfinite(m.varLoc0)) m.flags |= kFlagBadVariance;

  const Acts::Vector2 lp(m.loc0, m.loc1);
  bool inside = true;
  switch (m_cfg.boundsCheck) {
    case BoundsCheck::None:
      break;
    case BoundsCheck::ActiveArea:
      if (e->activeArea) {
        inside = e->activeArea->inside(lp, m_cfg.boundsTolerance);
        break;
      }
      [[fallthrough]];
    case BoundsCheck::Surface:
      inside = m_cfg.boundsTolerance > 0
                   ? e->surface->insideBounds(lp, Acts::BoundaryTolerance::AbsoluteEuclidean(m_cfg.boundsTolerance))
                   : e->surface->insideBounds(lp, Acts::BoundaryTolerance::None());
      break;
  }
  if (!inside) m.flags |= kFlagOutsideBounds;
  return m;
}

std::vector<MappedMeasurement> HpsMeasurementMapper::mapAll(std::span<const StripCluster> clusters,
                                                            const Acts::GeometryContext& gctx,
                                                            MapperStats* stats) const {
  std::vector<MappedMeasurement> out;
  out.reserve(clusters.size());
  MapperStats s;
  for (const auto& c : clusters) {
    MappedMeasurement m = map(c, gctx);
    ++s.nInput;
    if (m.flags & kFlagUnknownSensor) {
      ++s.nUnknownSensor;
    } else {
      ++s.perSensor[m.sensorId];
      if (std::abs(m.w) > s.maxAbsW) {
        s.maxAbsW = std::abs(m.w);
        s.maxAbsWSensor = m.sensorId;
      }
    }
    if (m.flags & kFlagOffPlane) ++s.nOffPlane;
    if (m.flags & kFlagOutsideBounds) ++s.nOutsideBounds;
    if (m.flags & kFlagBadVariance) ++s.nBadVariance;
    if (m.flags & m_cfg.dropMask) {
      ++s.nDropped;
      continue;
    }
    ++s.nOutput;
    out.push_back(m);
  }
  if (stats) *stats += s;
  return out;
}

}  // namespace hpsacts
