#include "hpsacts/HpsCellId.h"

#include <format>
#include <stdexcept>

namespace hpsacts {
namespace {

struct Field {
  const char* name;
  int offset;
  int width;
  bool isSigned;
};
constexpr Field kSystem{"system", 0, 6, false};
constexpr Field kBarrel{"barrel", 6, 3, false};
constexpr Field kLayer{"layer", 9, 4, false};
constexpr Field kModule{"module", 13, 12, false};
constexpr Field kSensor{"sensor", 25, 1, false};
constexpr Field kSide{"side", 32, 2, true};
constexpr Field kStrip{"strip", 34, 12, false};

constexpr std::uint64_t mask(const Field& f) { return (std::uint64_t{1} << f.width) - 1; }

int get(std::uint64_t id, const Field& f) {
  const std::uint64_t raw = (id >> f.offset) & mask(f);
  if (f.isSigned && (raw >> (f.width - 1)) != 0) {
    return static_cast<int>(static_cast<std::int64_t>(raw) - (std::int64_t{1} << f.width));
  }
  return static_cast<int>(raw);
}

std::uint64_t put(int value, const Field& f) {
  const std::int64_t lo = f.isSigned ? -(std::int64_t{1} << (f.width - 1)) : 0;
  const std::int64_t hi = f.isSigned ? (std::int64_t{1} << (f.width - 1)) - 1 : (std::int64_t{1} << f.width) - 1;
  if (value < lo || value > hi) {
    throw std::out_of_range(std::format("HpsCellId: {} = {} outside [{}, {}]", f.name, value, lo, hi));
  }
  return (static_cast<std::uint64_t>(static_cast<std::int64_t>(value)) & mask(f)) << f.offset;
}

}  // namespace

HpsCellId HpsCellId::decode(std::uint64_t id) {
  HpsCellId c;
  c.system = get(id, kSystem);
  c.barrel = get(id, kBarrel);
  c.layer = get(id, kLayer);
  c.module = get(id, kModule);
  c.sensor = get(id, kSensor);
  c.side = get(id, kSide);
  c.strip = get(id, kStrip);
  return c;
}

std::uint64_t HpsCellId::encode() const {
  return put(system, kSystem) | put(barrel, kBarrel) | put(layer, kLayer) | put(module, kModule) |
         put(sensor, kSensor) | put(side, kSide) | put(strip, kStrip);
}

std::string HpsCellId::toString() const {
  return std::format("system {} barrel {} layer {} module {} sensor {} side {} strip {}", system, barrel, layer,
                     module, sensor, side, strip);
}

std::int64_t sensorIdFromCellId(std::uint64_t cellId) {
  HpsCellId c = HpsCellId::decode(cellId);
  c.side = 0;
  c.strip = 0;
  return static_cast<std::int64_t>(c.encode());
}

}  // namespace hpsacts
