// HpsCellId: known values, encode/decode round trip, sensor id of real raw-hit cell IDs.
#define BOOST_TEST_MODULE HpsCellId
#include "TestUtils.h"

#include "hpsacts/HpsCellId.h"

#include <format>
#include <random>
#include <set>

using hpsacts::HpsCellId;
using hpsacts::sensorIdFromCellId;
namespace T = hpsacts::test;

BOOST_AUTO_TEST_CASE(known_values) {
  // migration plan section 4: 8645769167873 -> system 1, layer 2, module 0, side 1, strip 503
  const HpsCellId c = HpsCellId::decode(8645769167873ull);
  BOOST_TEST(c.system == 1);
  BOOST_TEST(c.barrel == 0);
  BOOST_TEST(c.layer == 2);
  BOOST_TEST(c.module == 0);
  BOOST_TEST(c.sensor == 0);
  BOOST_TEST(c.side == 1);
  BOOST_TEST(c.strip == 503);
  BOOST_TEST(c.encode() == 8645769167873ull);
  // its sensor: module_L1t_halfmodule_stereo_sensor0, sensor_id 1025 in the geometry JSON
  BOOST_TEST(sensorIdFromCellId(8645769167873ull) == 1025);

  // hand-built: every field at a distinct value, bit by bit
  HpsCellId h{.system = 0x2a, .barrel = 5, .layer = 0xc, .module = 0xabc, .sensor = 1, .side = -1, .strip = 0x123};
  const std::uint64_t expect = 0x2aull | (5ull << 6) | (0xcull << 9) | (0xabcull << 13) | (1ull << 25) |
                               (3ull << 32) /* -1 in 2 bits */ | (0x123ull << 34);
  BOOST_TEST(h.encode() == expect);
  BOOST_TEST(HpsCellId::decode(expect) == h);
  // side -2 is 0b10
  h.side = -2;
  BOOST_TEST(((h.encode() >> 32) & 3u) == 2u);
  BOOST_TEST(HpsCellId::decode(h.encode()).side == -2);
  // LCIO words
  BOOST_TEST(hpsacts::cellIdFromLcio(1025, 2013) == 8645769167873ull);
  BOOST_TEST(hpsacts::cellIdFromLcio(-1, 0) == 0xffffffffull);  // cellID0 is not sign-extended
}

BOOST_AUTO_TEST_CASE(out_of_range_throws) {
  BOOST_CHECK_THROW((HpsCellId{.side = 2}.encode()), std::out_of_range);
  BOOST_CHECK_THROW((HpsCellId{.side = -3}.encode()), std::out_of_range);
  BOOST_CHECK_THROW((HpsCellId{.layer = 16}.encode()), std::out_of_range);
  BOOST_CHECK_THROW((HpsCellId{.strip = 4096}.encode()), std::out_of_range);
  BOOST_CHECK_THROW((HpsCellId{.system = -1}.encode()), std::out_of_range);
}

BOOST_AUTO_TEST_CASE(round_trip_random) {
  std::mt19937_64 rng(12345);
  auto uni = [&](int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(rng); };
  int nNegSide = 0;
  for (int i = 0; i < 100000; ++i) {
    HpsCellId c{.system = uni(0, 63), .barrel = uni(0, 7), .layer = uni(0, 15), .module = uni(0, 4095),
                .sensor = uni(0, 1), .side = uni(-2, 1), .strip = uni(0, 4095)};
    nNegSide += c.side < 0;
    const std::uint64_t id = c.encode();
    BOOST_REQUIRE(HpsCellId::decode(id) == c);
    // the sensor id clears exactly side and strip
    HpsCellId s = c;
    s.side = 0;
    s.strip = 0;
    BOOST_REQUIRE(sensorIdFromCellId(id) == static_cast<std::int64_t>(s.encode()));
    BOOST_REQUIRE(sensorIdFromCellId(id) == static_cast<std::int64_t>(id & 0xffffffffull));
  }
  BOOST_TEST(nNegSide > 40000);
}

// sensorIdFromCellId on every raw-hit cell ID of the exporter jsonl: equals the JSON sensor_id of the
// sensor named in the same record.
BOOST_AUTO_TEST_CASE(real_cell_ids) {
  const std::string hits = T::option("hits");
  if (T::skipIfMissing(hits, "hits jsonl")) return;
  std::string geo = hits;
  geo.replace(geo.rfind("_hits.jsonl"), std::string::npos, "_geometry.json");
  if (T::skipIfMissing(geo, "geometry json")) return;

  std::ifstream in(geo);
  const auto g = nlohmann::json::parse(in);
  std::map<std::string, std::int64_t> idOfName;
  for (const auto& s : g.at("sensors")) {
    // sensor_id is written as a string by the exporter; accept both
    const auto& v = s.at("sensor_id");
    idOfName[s.at("name")] = v.is_string() ? std::stoll(v.get<std::string>()) : v.get<std::int64_t>();
  }
  std::size_t n = 0;
  std::set<int> sides;
  for (const auto& ev : T::readJsonl(hits)) {
    for (const auto& h : ev.at("hits")) {
      const auto cell = h.at("cell_id").get<std::uint64_t>();
      const auto c = HpsCellId::decode(cell);
      BOOST_REQUIRE(idOfName.contains(h.at("sensor")));
      BOOST_REQUIRE_EQUAL(sensorIdFromCellId(cell), idOfName.at(h.at("sensor")));
      BOOST_REQUIRE_EQUAL(c.layer, h.at("layer").get<int>());
      BOOST_REQUIRE_EQUAL(c.module, h.at("module").get<int>());
      BOOST_REQUIRE(c.strip < 640);
      BOOST_REQUIRE_EQUAL(c.encode(), cell);  // no bits outside the fields
      sides.insert(c.side);
      ++n;
    }
  }
  BOOST_TEST(n > 0u);
  std::string sideList;
  for (int s : sides) sideList += std::format(" {}", s);
  std::cout << std::format("real_cell_ids: {} raw-hit cell IDs, all match their sensor_id; side values:{}\n", n,
                           sideList);
}
