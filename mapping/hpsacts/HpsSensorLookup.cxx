#include "hpsacts/HpsSensorLookup.h"

#include "hpsacts/HpsGeometry.h"

#include <Acts/Surfaces/RectangleBounds.hpp>

#include <format>
#include <stdexcept>
#include <unordered_map>

namespace hpsacts {

void SensorLookup::add(SensorEntry entry, std::shared_ptr<const void> keepAlive) {
  if (entry.surface == nullptr) {
    throw std::invalid_argument(std::format("SensorLookup: null surface for sensor id {}", entry.sensorId));
  }
  if (!m_index.emplace(entry.sensorId, m_entries.size()).second) {
    throw std::invalid_argument(std::format("SensorLookup: duplicate sensor id {}", entry.sensorId));
  }
  m_entries.push_back(entry);
  if (keepAlive) m_keepAlive.push_back(std::move(keepAlive));
}

LocalRectangle SensorLookup::activeArea(const SensorSpec& s) {
  const Acts::Vector2 c(s.activeCenter.x(), s.activeCenter.y());
  return {c - s.activeHalfLengths, c + s.activeHalfLengths};
}

std::optional<Acts::RotationMatrix3> SensorLookup::frameRotation(const SvtSpec& spec, const Acts::GeometryContext& gctx,
                                                                double tolerance) const {
  std::unordered_map<std::int64_t, const SensorSpec*> byId;
  for (const auto& s : spec.sensors) byId.emplace(s.sensorId, &s);
  std::optional<Acts::RotationMatrix3> q;
  for (const auto& e : m_entries) {
    auto it = byId.find(e.sensorId);
    if (it == byId.end()) return std::nullopt;
    const Acts::RotationMatrix3 qi = e.surface->localToGlobalTransform(gctx).linear() * it->second->rotation.transpose();
    if (!q) {
      q = qi;
    } else if ((qi - *q).norm() > tolerance) {
      return std::nullopt;
    }
  }
  return q;
}

SensorLookup SensorLookup::fromTrackingGeometry(const HpsTrackingGeometry& tg) {
  SensorLookup out;
  for (const auto& [sensorId, index] : tg.bySensorId) {
    const HpsSensorElement* el = tg.findBySensorId(sensorId);
    if (el == nullptr) throw std::logic_error(std::format("tracking geometry: no element for sensor id {}", sensorId));
    const Acts::Surface& surf = el->surface();
    out.add({sensorId, &surf, surf.geometryId(), activeArea(el->spec())}, tg.elements.at(index));
  }
  out.setDetToGlobal(detToFrame(tg.frame));
  return out;
}

SensorLookup SensorLookup::fromSpec(const SvtSpec& spec, const StandaloneOptions& opt) {
  SensorLookup out;
  for (std::size_t i = 0; i < spec.sensors.size(); ++i) {
    const SensorSpec& s = spec.sensors[i];
    const double hu = opt.physicalBounds ? s.halfLengths.x() : s.activeHalfLengths.x();
    const double hv = opt.physicalBounds ? s.halfLengths.y() : s.activeHalfLengths.y();
    const Acts::Vector2 c = opt.physicalBounds ? Acts::Vector2(s.center.x(), s.center.y())
                                               : Acts::Vector2(s.activeCenter.x(), s.activeCenter.y());
    auto bounds = std::make_shared<Acts::RectangleBounds>(Acts::Vector2(c.x() - hu, c.y() - hv),
                                                          Acts::Vector2(c.x() + hu, c.y() + hv));
    auto el = std::make_shared<HpsSensorElement>(s, bounds, nullptr, 2 * s.halfLengths.z());
    Acts::GeometryIdentifier id{};
    if (opt.volume != 0) id = Acts::GeometryIdentifier().withVolume(opt.volume).withSensitive(i + 1);
    el->surface().assignGeometryId(id);
    out.add({s.sensorId, &el->surface(), id, activeArea(s)}, el);
  }
  out.setDetToGlobal(detToFrame(spec.frame));
  return out;
}

}  // namespace hpsacts
