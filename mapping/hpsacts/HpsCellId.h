#pragma once
// HPS SVT cell ID (LCIO cellID0/cellID1 of an SVT RawTrackerHit), compact.xml readout
//   system:6,barrel:3,layer:4,module:12,sensor:1,side:32:-2,strip:12
// Bit layout (LSB first):
//   system  bits  0- 5  (6, unsigned)
//   barrel  bits  6- 8  (3, unsigned)
//   layer   bits  9-12  (4, unsigned)
//   module  bits 13-24  (12, unsigned)
//   sensor  bit  25     (1, unsigned)
//   (bits 26-31 unused)
//   side    bits 32-33  (2, SIGNED: -2..1; "side:32:-2" = start bit 32, width 2, signed)
//   strip   bits 34-45  (12, unsigned)
// Example: 8645769167873 -> system 1, barrel 0, layer 2, module 0, sensor 0, side 1, strip 503.
//
// Sensor id (the geometry JSON "sensor_id", lcsim HpsSiSensor::getIdentifier()): the cell ID with
// the side AND strip fields set to 0. This is what hps-java does to find the sensor of a raw hit
// (e.g. GBLRefitterDriver / KalmanPatRecPlots: expId.setValue(side, 0); expId.setValue(strip, 0)).
// All SVT raw hits in the 2021 exports have side = +1, while every sensor_id has side = 0, so
// "cellID with only the strip zeroed" would NOT match. Because side and strip are the only fields
// above bit 31, the sensor id equals the low 32 bits (= LCIO cellID0) of the raw-hit cell ID.
//
// NB: the cellID of a StripClusterer_SiTrackerHitStrip1D cluster is 0 in LCIO; use the cell ID of
// its first raw hit (getRawHits()[0]).
#include <cstdint>
#include <ostream>
#include <string>

namespace hpsacts {

struct HpsCellId {
  int system = 0;
  int barrel = 0;
  int layer = 0;
  int module = 0;
  int sensor = 0;
  int side = 0;  // signed, -2..1
  int strip = 0;

  /// Decode a 64-bit cell ID. Bits outside the fields are ignored.
  static HpsCellId decode(std::uint64_t cellId);
  /// Encode; throws std::out_of_range if a field does not fit its width.
  std::uint64_t encode() const;

  bool operator==(const HpsCellId&) const = default;
  std::string toString() const;
};

inline std::ostream& operator<<(std::ostream& os, const HpsCellId& c) { return os << c.toString(); }

/// 64-bit cell ID from the two LCIO 32-bit words (cellID0 = low, cellID1 = high).
constexpr std::uint64_t cellIdFromLcio(int cellID0, int cellID1) {
  return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(cellID1)) << 32) |
         static_cast<std::uint64_t>(static_cast<std::uint32_t>(cellID0));
}

/// Sensor id of a raw-hit cell ID: side and strip fields cleared (see the header comment).
std::int64_t sensorIdFromCellId(std::uint64_t cellId);

}  // namespace hpsacts
