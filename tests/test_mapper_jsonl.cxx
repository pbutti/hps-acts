// Data test: every cluster of the hps-java exporter's *_hits.jsonl, mapped onto the exported geometry,
// must reproduce the exporter's sensor-local position (lcsim SiTrackerHitStrip1D in SENSOR coordinates).
// With --mismatched 1 (clusters made with another detector than the JSON's) the clusters must be flagged
// off-plane instead, with w equal to the exporter's local[2].
// Lookups: standalone sensors in the detector frame, standalone sensors in the tracking frame, and the
// tracking geometry if it can be built from this JSON.
#define BOOST_TEST_MODULE HpsMeasurementMapperJsonl
#include "TestUtils.h"

#include "hpsacts/HpsCellId.h"
#include "hpsacts/HpsGeometry.h"
#include "hpsacts/HpsMeasurementMapper.h"
#include "hpsacts/HpsSensorLookup.h"

#include <chrono>
#include <format>
#include <cmath>
#include <map>
#include <optional>

using namespace hpsacts;
namespace T = hpsacts::test;

namespace {
const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();

struct Result {
  std::size_t nEvents = 0, nHits = 0, nWrongSensor = 0;
  double maxDu = 0, maxDv = 0, maxDw = 0, maxW = 0;
  MapperStats stats;
  std::size_t nBadGeoId = 0;
  std::vector<MappedMeasurement> all;  // every measurement, in jsonl order
};

/// A strip-like covariance (the jsonl has no global covariance): large along a fixed direction
/// close to x_det, small elsewhere, different for every hit; only used to compare var(loc0) between
/// lookups.
Acts::SquareMatrix3 fakeCov(std::size_t k) {
  const Acts::Vector3 a = Acts::Vector3(1, 0.03 * std::sin(k), -0.03).normalized();
  return 225.0 * a * a.transpose() + (1e-4 + 1e-6 * (k % 13)) * Acts::SquareMatrix3::Identity();
}

/// `q`: explicit detToGlobal, or nullopt for the lookup's default. `tg`: if given, every geoId must be
/// the surface id of tg.findBySensorId(sensorId).
Result run(const std::vector<nlohmann::json>& events, const SvtSpec& spec, std::shared_ptr<const SensorLookup> lookup,
           std::optional<Acts::RotationMatrix3> q, const HpsTrackingGeometry* tg = nullptr) {
  std::map<std::string, std::int64_t> idOfName;
  for (const auto& s : spec.sensors) idOfName[s.name] = s.sensorId;
  HpsMeasurementMapper::Config cfg;
  cfg.detToGlobal = q;  // nullopt: lookup default
  cfg.dropMask = kFlagNone;  // keep everything, so output index i = input i
  HpsMeasurementMapper mapper(cfg, std::move(lookup));
  Result r;
  for (const auto& ev : events) {
    std::vector<StripCluster> cl;
    for (const auto& h : ev.at("hits")) {
      StripCluster c;
      c.cellId = h.at("cell_id").get<std::uint64_t>();
      c.globalPos = T::vec3(h.at("global"));
      c.globalCov = fakeCov(r.all.size() + cl.size());
      c.time = h.at("time").get<double>();
      c.nStrips = h.at("nstrips").get<int>();
      c.index = h.at("index").get<std::size_t>();
      cl.push_back(c);
    }
    const auto out = mapper.mapAll(cl, gctx, &r.stats);
    BOOST_REQUIRE_EQUAL(out.size(), cl.size());
    for (std::size_t i = 0; i < out.size(); ++i) {
      const auto& h = ev.at("hits").at(i);
      const auto& m = out[i];
      const Acts::Vector3 loc = T::vec3(h.at("local"));
      if (m.sensorId != idOfName.at(h.at("sensor"))) ++r.nWrongSensor;
      BOOST_REQUIRE_MESSAGE(!(m.flags & kFlagUnknownSensor), "unknown sensor " << m.sensorId);
      BOOST_REQUIRE(m.index == i);
      r.maxDu = std::max(r.maxDu, std::abs(m.loc0 - loc.x()));
      r.maxDv = std::max(r.maxDv, std::abs(m.loc1 - loc.y()));
      r.maxDw = std::max(r.maxDw, std::abs(m.w - loc.z()));
      r.maxW = std::max(r.maxW, std::abs(m.w));
      if (tg) {
        const HpsSensorElement* el = tg->findBySensorId(m.sensorId);
        if (el == nullptr || el->surface().geometryId() != m.geoId ||
            m.geoId.volume() != static_cast<std::uint64_t>(el->spec().moduleLayer() + 1)) {
          ++r.nBadGeoId;
        }
      }
      r.all.push_back(m);
      ++r.nHits;
    }
    ++r.nEvents;
  }
  return r;
}

/// `mismatched`: the clusters were made with another geometry (negative test): they must be flagged
/// off-plane, and w must still equal the exporter's local[2].
void report(const std::string& name, const Result& r, bool mismatched) {
  std::cout << std::format(
      "{}: events {}  hits {}  wrong sensor {}  max|loc0-local[0]| {:.3g} mm  max|loc1-local[1]| {:.3g} mm  "
      "max|w-local[2]| {:.3g} mm  max|w| {:.3g} mm\n  stats: {}\n",
      name, r.nEvents, r.nHits, r.nWrongSensor, r.maxDu, r.maxDv, r.maxDw, r.maxW, r.stats.summary());
  BOOST_TEST(r.nHits > 0u);
  BOOST_TEST(r.nWrongSensor == 0u);
  BOOST_TEST(r.nBadGeoId == 0u);
  BOOST_TEST(r.maxDu < 1e-6);
  BOOST_TEST(r.maxDv < 1e-6);
  BOOST_TEST(r.maxDw < 1e-6);
  BOOST_TEST(r.stats.nUnknownSensor == 0u);
  if (mismatched) {
    BOOST_TEST(r.stats.nOffPlane > 0u);
    BOOST_TEST(r.maxW > 0.1);
  } else {
    BOOST_TEST(r.maxW < 1e-6);
    BOOST_TEST(r.stats.nOffPlane == 0u);
  }
}
}  // namespace

BOOST_AUTO_TEST_CASE(exporter_hits) {
  const std::string geo = T::option("geometry"), hits = T::option("hits");
  if (T::skipIfMissing(geo, "geometry json") || T::skipIfMissing(hits, "hits jsonl")) return;
  const auto t0 = std::chrono::steady_clock::now();
  const bool mismatched = T::option("mismatched", "0") == "1";
  const SvtSpec spec = readSvtJson(geo);
  const auto events = T::readJsonl(hits);

  // reference: standalone sensors in the detector frame (identity)
  const Result ref = run(events, spec, std::make_shared<SensorLookup>(SensorLookup::fromSpec(spec)), std::nullopt);
  report("standalone(det)", ref, mismatched);
  {
    // tracking frame by rotating the spec here, rotation given explicitly (independent of the library)
    SvtSpec rot = spec;
    for (auto& x : rot.sensors) {
      x.translation = T::detToTrk() * x.translation;
      x.rotation = T::detToTrk() * x.rotation;
    }
    auto lookup = std::make_shared<SensorLookup>(SensorLookup::fromSpec(rot));
    BOOST_TEST((lookup->frameRotation(spec, gctx).value() - T::detToTrk()).norm() < 1e-12);
    report("standalone(trk, rotated here)", run(events, spec, lookup, T::detToTrk()), mismatched);
  }
  // the real tracking geometry, in both frames, mapper with its default (lookup) rotation
  std::map<Frame, Result> tgRes;
  for (Frame frame : {Frame::Tracking, Frame::Detector}) {
    BuildOptions opt;
    opt.frame = frame;
    const auto tg = std::make_shared<HpsTrackingGeometry>(buildTrackingGeometry(spec, gctx, opt));
    auto lookup = std::make_shared<SensorLookup>(SensorLookup::fromTrackingGeometry(*tg));
    BOOST_TEST((lookup->detToGlobal() - lookup->frameRotation(spec, gctx).value()).norm() < 1e-12);
    BOOST_TEST((lookup->detToGlobal() - (frame == Frame::Tracking ? T::detToTrk() : Acts::RotationMatrix3::Identity()))
                   .norm() < 1e-12);
    tgRes[frame] = run(events, spec, lookup, std::nullopt, tg.get());
    report(std::format("tracking-geometry({})", frameName(frame)), tgRes[frame], mismatched);
  }
  // Tracking vs Detector build vs standalone: same geoIds (the two builds), same loc0, var(loc0)
  const auto& rt = tgRes.at(Frame::Tracking).all;
  const auto& rd = tgRes.at(Frame::Detector).all;
  BOOST_REQUIRE(rt.size() == ref.all.size() && rd.size() == ref.all.size());
  std::size_t nGeoDiff = 0;
  double dLoc0 = 0, dVar = 0, dW = 0;
  for (std::size_t i = 0; i < rt.size(); ++i) {
    nGeoDiff += rt[i].geoId != rd[i].geoId;
    for (const auto* o : {&rd[i], &ref.all[i]}) {
      dLoc0 = std::max(dLoc0, std::abs(rt[i].loc0 - o->loc0));
      dW = std::max(dW, std::abs(rt[i].w - o->w));
      dVar = std::max(dVar, std::abs(rt[i].varLoc0 / o->varLoc0 - 1));
    }
  }
  std::cout << std::format(
      "tracking vs detector build vs standalone(det): geoId differences {}  max|dloc0| {:.3g} mm  max|dw| {:.3g} mm  "
      "max rel dvar {:.3g}\n",
      nGeoDiff, dLoc0, dW, dVar);
  BOOST_TEST(nGeoDiff == 0u);
  BOOST_TEST(dLoc0 < 1e-9);
  BOOST_TEST(dW < 1e-9);
  BOOST_TEST(dVar < 1e-9);
  std::cout << std::format("exporter_hits: {:.2f} s\n",
                           std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
