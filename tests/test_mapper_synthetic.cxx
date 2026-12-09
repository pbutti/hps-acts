// HpsMeasurementMapper on synthetic clusters:
//  - per sensor of a real geometry (Pass2FEE): standalone lookup and tracking-geometry lookup
//  - plane / bounds tolerances, unknown sensors, drop policy, statistics
//  - covariance projection
//  - frame rotation invariance on toy PlaneSurfaces
#define BOOST_TEST_MODULE HpsMeasurementMapperSynthetic
#include "TestUtils.h"

#include "hpsacts/HpsCellId.h"
#include "hpsacts/HpsGeometry.h"
#include "hpsacts/HpsMeasurementMapper.h"
#include "hpsacts/HpsSensorLookup.h"

#include <Acts/Surfaces/PlaneSurface.hpp>
#include <Acts/Surfaces/RectangleBounds.hpp>

#include <format>
#include <memory>
#include <map>
#include <set>

using namespace hpsacts;
namespace T = hpsacts::test;

namespace {

const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();

/// raw-hit cell ID on a sensor (side +1 as in the data, given strip)
std::uint64_t cellOn(std::int64_t sensorId, int strip = 100) {
  HpsCellId c = HpsCellId::decode(static_cast<std::uint64_t>(sensorId));
  c.side = 1;
  c.strip = strip;
  return c.encode();
}

struct Frame3 {
  Acts::Vector3 u, v, w;
};
Frame3 axes(const Acts::Surface& s) {
  const auto& l = s.localToGlobalTransform(gctx).linear();
  return {l.col(0), l.col(1), l.col(2)};
}

const Acts::RectangleBounds& rect(const Acts::Surface& s) {
  return dynamic_cast<const Acts::RectangleBounds&>(s.bounds());
}

/// cluster at local (u, v, w) of the entry's surface, given in the detector frame for a mapper whose
/// detToGlobal is `q` (x_det = q^T x_global, C_det = q^T C q)
StripCluster clusterAt(const SensorEntry& e, const Acts::Vector3& local, const Acts::SquareMatrix3& covGlobal,
                       const Acts::RotationMatrix3& q, std::size_t index = 0, int strip = 100) {
  StripCluster c;
  c.cellId = cellOn(e.sensorId, strip);
  c.globalPos = q.transpose() * (e.surface->localToGlobalTransform(gctx) * local);
  c.globalCov = q.transpose() * covGlobal * q;
  c.time = 12.5;
  c.nStrips = 2;
  c.index = index;
  return c;
}

/// sigma_u^2 u u^T + sigma_v^2 v v^T + eps w w^T in global coordinates
Acts::SquareMatrix3 stripCov(const Frame3& f, double su2, double sv2, double eps) {
  return su2 * f.u * f.u.transpose() + sv2 * f.v * f.v.transpose() + eps * f.w * f.w.transpose();
}

/// Lookups on a real geometry, plus the detector -> global rotation each one needs.
struct GeoSetup {
  std::string name;
  SvtSpec spec;  // detector frame, as read from the JSON
  std::shared_ptr<const SensorLookup> lookup;
  Acts::RotationMatrix3 q = Acts::RotationMatrix3::Identity();  // from frameRotation (surfaces vs JSON)
  /// true: the mapper gets q explicitly (the lookup does not know its frame); false: the mapper uses
  /// the lookup's default detToGlobal, which must equal q
  bool explicitQ = false;
  std::shared_ptr<HpsTrackingGeometry> tg;  // keeps the tracking geometry alive
};

HpsMeasurementMapper::Config baseConfig(const GeoSetup& s) {
  HpsMeasurementMapper::Config cfg;
  if (s.explicitQ) cfg.detToGlobal = s.q;
  return cfg;
}

std::vector<GeoSetup> setups() {
  static std::vector<GeoSetup> cache = [] {
    std::vector<GeoSetup> out;
    const std::string path = T::option("geometry");
    if (T::skipIfMissing(path, "geometry json")) return out;
    const SvtSpec spec = readSvtJson(path);
    {
      GeoSetup s{.name = "standalone(det)", .spec = spec};
      s.lookup = std::make_shared<SensorLookup>(SensorLookup::fromSpec(spec));
      s.q = s.lookup->frameRotation(spec, gctx).value();
      out.push_back(std::move(s));
    }
    {
      // standalone sensors placed in the tracking frame by rotating the spec here (no library helper)
      SvtSpec rot = spec;
      for (auto& x : rot.sensors) {
        x.translation = T::detToTrk() * x.translation;
        x.rotation = T::detToTrk() * x.rotation;
      }
      GeoSetup s{.name = "standalone(trk, rotated here)", .spec = spec, .explicitQ = true};
      s.lookup = std::make_shared<SensorLookup>(SensorLookup::fromSpec(rot));
      s.q = s.lookup->frameRotation(spec, gctx).value();
      out.push_back(std::move(s));
    }
    {
      GeoSetup s{.name = "standalone(trk, toFrame)", .spec = spec};
      s.lookup = std::make_shared<SensorLookup>(SensorLookup::fromSpec(toFrame(spec, Frame::Tracking)));
      s.q = s.lookup->frameRotation(spec, gctx).value();
      out.push_back(std::move(s));
    }
    for (Frame frame : {Frame::Tracking, Frame::Detector}) {
      GeoSetup s{.name = std::format("tracking-geometry({})", frameName(frame)), .spec = spec};
      BuildOptions opt;
      opt.frame = frame;
      s.tg = std::make_shared<HpsTrackingGeometry>(buildTrackingGeometry(spec, gctx, opt));
      s.lookup = std::make_shared<SensorLookup>(SensorLookup::fromTrackingGeometry(*s.tg));
      const auto q = s.lookup->frameRotation(spec, gctx);
      BOOST_REQUIRE_MESSAGE(q.has_value(), "tracking geometry: sensors are not one global rotation of the JSON");
      s.q = *q;
      out.push_back(std::move(s));
    }
    return out;
  }();
  return cache;
}

}  // namespace

// ------------------------------------------------------------------ lookups
BOOST_AUTO_TEST_CASE(lookups_consistent) {
  auto ss = setups();
  if (ss.empty()) return;
  for (const auto& s : ss) {
    BOOST_TEST_CONTEXT(s.name) {
      BOOST_TEST(s.lookup->size() == s.spec.sensors.size());
      std::set<std::uint64_t> geoIds;
      for (const auto& sp : s.spec.sensors) {
        const SensorEntry* e = s.lookup->find(sp.sensorId);
        BOOST_REQUIRE(e != nullptr);
        BOOST_TEST(e->geoId == e->surface->geometryId());
        BOOST_TEST(e->geoId.sensitive() > 0u);
        geoIds.insert(e->geoId.value());
        BOOST_TEST(e->activeArea.has_value());
      }
      BOOST_TEST(geoIds.size() == s.spec.sensors.size());  // unique
      if (!s.explicitQ) {
        // the lookup's default rotation is the one its surfaces really have
        BOOST_TEST((s.lookup->detToGlobal() - s.q).norm() < 1e-12);
        BOOST_TEST((HpsMeasurementMapper(HpsMeasurementMapper::Config{}, s.lookup).detToGlobal() - s.q).norm() < 1e-12);
      }
      if (s.tg) {
        // geometry ids: the element's surface id; volume = module layer + 1; sensitive ids 1..n per volume
        std::map<std::uint64_t, std::set<std::uint64_t>> sensitivePerVolume;
        for (const auto& e : s.lookup->entries()) {
          const HpsSensorElement* el = s.tg->findBySensorId(e.sensorId);
          BOOST_REQUIRE(el != nullptr);
          BOOST_TEST(e.surface == &el->surface());
          BOOST_TEST(e.geoId == el->surface().geometryId());
          BOOST_TEST(e.geoId.volume() == static_cast<std::uint64_t>(el->spec().moduleLayer() + 1));
          BOOST_TEST(s.tg->findByGeometryId(e.geoId.value()) == el);
          sensitivePerVolume[e.geoId.volume()].insert(e.geoId.sensitive());
        }
        BOOST_TEST(sensitivePerVolume.size() == 7u);
        for (const auto& [vol, ids] : sensitivePerVolume) {
          BOOST_TEST(*ids.begin() == 1u);
          BOOST_TEST(*ids.rbegin() == ids.size());
        }
      }
      const double dI = (s.q - Acts::RotationMatrix3::Identity()).norm();
      const double dT = (s.q - T::detToTrk()).norm();
      std::cout << std::format("{}: {} sensors, frame rotation = {}\n", s.name, s.lookup->size(),
                               dI < 1e-12 ? "identity (detector frame)"
                               : dT < 1e-12 ? "det->trk (tracking frame)"
                                            : "OTHER");
      BOOST_TEST((dI < 1e-12 || dT < 1e-12));
    }
  }
  SensorLookup l;
  auto surf = Acts::Surface::makeShared<Acts::PlaneSurface>(Acts::Transform3::Identity());
  l.add({7, surf.get(), {}, std::nullopt}, surf);
  BOOST_CHECK_THROW(l.add({7, surf.get(), {}, std::nullopt}), std::invalid_argument);
  BOOST_CHECK_THROW(l.add({8, nullptr, {}, std::nullopt}), std::invalid_argument);
  BOOST_TEST(l.find(9) == nullptr);
}

BOOST_AUTO_TEST_CASE(tracking_geometry_frames_same_ids) {
  auto ss = setups();
  if (ss.empty()) return;
  const GeoSetup* trk = nullptr;
  const GeoSetup* det = nullptr;
  for (const auto& s : ss) {
    if (s.name == "tracking-geometry(tracking)") trk = &s;
    if (s.name == "tracking-geometry(detector)") det = &s;
  }
  BOOST_REQUIRE(trk && det);
  BOOST_TEST((trk->q - T::detToTrk()).norm() < 1e-12);
  BOOST_TEST((det->q - Acts::RotationMatrix3::Identity()).norm() < 1e-12);
  for (const auto& e : trk->lookup->entries()) {
    BOOST_TEST(det->lookup->find(e.sensorId)->geoId == e.geoId);
  }
}

// ------------------------------------------------------------------ on-plane points
BOOST_AUTO_TEST_CASE(on_plane_random_points) {
  auto ss = setups();
  if (ss.empty()) return;
  std::mt19937_64 rng(1);
  for (const auto& s : ss) {
    HpsMeasurementMapper::Config cfg = baseConfig(s);
    HpsMeasurementMapper mapper(cfg, s.lookup);
    double maxDu = 0, maxDv = 0, maxW = 0, maxDvar = 0, maxDg2l = 0;
    std::size_t n = 0;
    for (const auto& e : s.lookup->entries()) {
      const auto& b = rect(*e.surface);
      const Frame3 f = axes(*e.surface);
      std::uniform_real_distribution<double> du(b.min().x() + 1e-6, b.max().x() - 1e-6);
      std::uniform_real_distribution<double> dv(b.min().y() + 1e-6, b.max().y() - 1e-6);
      for (int k = 0; k < 200; ++k) {
        const double u = du(rng), v = dv(rng);
        const double su2 = std::pow(0.006 + 0.01 * (k % 7), 2);
        const auto c = clusterAt(e, {u, v, 0}, stripCov(f, su2, 225.0, 1e-6), s.q, k);
        const auto m = mapper.map(c, gctx);
        BOOST_TEST_CONTEXT(s.name << " sensor " << e.sensorId << " u " << u << " v " << v) {
          BOOST_REQUIRE_MESSAGE(m.flags == kFlagNone, flagsToString(m.flags));
          BOOST_REQUIRE(m.geoId == e.geoId);
          BOOST_REQUIRE(m.geoId == e.surface->geometryId());
          BOOST_REQUIRE(m.sensorId == e.sensorId);
          BOOST_REQUIRE(m.index == static_cast<std::size_t>(k));
        }
        // the ACTS surface's own globalToLocal on the global-frame point
        const Acts::Vector3 xg = s.q * c.globalPos;
        const auto g2l = e.surface->globalToLocal(gctx, xg, Acts::Vector3::UnitX(), 1e-6);
        BOOST_REQUIRE(g2l.ok());
        maxDu = std::max(maxDu, std::abs(m.loc0 - u));
        maxDv = std::max(maxDv, std::abs(m.loc1 - v));
        maxW = std::max(maxW, std::abs(m.w));
        maxDvar = std::max(maxDvar, std::abs(m.varLoc0 / su2 - 1));
        maxDg2l = std::max(maxDg2l, std::abs(m.loc0 - (*g2l)[0]) + std::abs(m.loc1 - (*g2l)[1]));
        ++n;
      }
    }
    std::cout << std::format(
        "{}: {} points: max|loc0-u| {:.2g}  max|loc1-v| {:.2g}  max|w| {:.2g}  max|var/su2-1| {:.2g}  "
        "max|mapper-globalToLocal| {:.2g}\n",
        s.name, n, maxDu, maxDv, maxW, maxDvar, maxDg2l);
    BOOST_TEST(maxDu < 1e-9);
    BOOST_TEST(maxDv < 1e-9);
    BOOST_TEST(maxW < 1e-9);
    BOOST_TEST(maxDvar < 1e-9);
    BOOST_TEST(maxDg2l < 1e-9);
  }
}

// ------------------------------------------------------------------ plane tolerance
BOOST_AUTO_TEST_CASE(off_plane_flag) {
  auto ss = setups();
  if (ss.empty()) return;
  for (const auto& s : ss) {
    for (double tol : {0.005, 0.1}) {
      HpsMeasurementMapper::Config cfg = baseConfig(s);
      cfg.planeTolerance = tol;
      HpsMeasurementMapper mapper(cfg, s.lookup);
      for (const auto& e : s.lookup->entries()) {
        const Frame3 f = axes(*e.surface);
        const auto cov = stripCov(f, 1e-4, 225, 0);
        const auto& b = rect(*e.surface);
        const Acts::Vector2 mid = 0.5 * (b.min() + b.max());
        for (double sign : {-1.0, 1.0}) {
          BOOST_TEST_CONTEXT(s.name << " sensor " << e.sensorId << " tol " << tol << " sign " << sign) {
            const auto out = mapper.map(clusterAt(e, {mid.x(), mid.y(), sign * (tol + 1e-6)}, cov, s.q), gctx);
            BOOST_TEST(out.flags == kFlagOffPlane);
            HPSACTS_CHECK_ABS(out.w, sign * (tol + 1e-6), 1e-9);
            HPSACTS_CHECK_ABS(out.loc0, mid.x(), 1e-9);
            const auto in = mapper.map(clusterAt(e, {mid.x(), mid.y(), sign * (tol - 1e-6)}, cov, s.q), gctx);
            BOOST_TEST(in.flags == kFlagNone);
          }
        }
      }
    }
  }
}

// ------------------------------------------------------------------ bounds
BOOST_AUTO_TEST_CASE(outside_bounds_flag) {
  auto ss = setups();
  if (ss.empty()) return;
  std::size_t nActiveOnly = 0;
  for (const auto& s : ss) {
    HpsMeasurementMapper::Config cfg = baseConfig(s);
    HpsMeasurementMapper surfMapper(cfg, s.lookup);
    cfg.boundsTolerance = 0.02;
    HpsMeasurementMapper tolMapper(cfg, s.lookup);
    cfg.boundsTolerance = 0;
    cfg.boundsCheck = HpsMeasurementMapper::BoundsCheck::ActiveArea;
    HpsMeasurementMapper activeMapper(cfg, s.lookup);
    cfg.boundsCheck = HpsMeasurementMapper::BoundsCheck::None;
    HpsMeasurementMapper noneMapper(cfg, s.lookup);
    for (const auto& e : s.lookup->entries()) {
      const Frame3 f = axes(*e.surface);
      const auto cov = stripCov(f, 1e-4, 225, 0);
      const auto& b = rect(*e.surface);
      const Acts::Vector2 mid = 0.5 * (b.min() + b.max());
      BOOST_TEST_CONTEXT(s.name << " sensor " << e.sensorId) {
        // 10 um beyond each of the 4 edges: flagged; with a 20 um tolerance: not flagged
        const std::vector<Acts::Vector2> outside = {{b.max().x() + 0.01, mid.y()},
                                                    {b.min().x() - 0.01, mid.y()},
                                                    {mid.x(), b.max().y() + 0.01},
                                                    {mid.x(), b.min().y() - 0.01}};
        for (const auto& p : outside) {
          const auto c = clusterAt(e, {p.x(), p.y(), 0}, cov, s.q);
          BOOST_TEST(surfMapper.map(c, gctx).flags == kFlagOutsideBounds);
          BOOST_TEST(tolMapper.map(c, gctx).flags == kFlagNone);
          BOOST_TEST(noneMapper.map(c, gctx).flags == kFlagNone);
          // still mapped
          HPSACTS_CHECK_ABS(surfMapper.map(c, gctx).loc0, p.x(), 1e-9);
        }
        // just inside the corner
        const auto corner = clusterAt(e, {b.max().x() - 1e-6, b.max().y() - 1e-6, 0}, cov, s.q);
        BOOST_TEST(surfMapper.map(corner, gctx).flags == kFlagNone);
        // between the active-area edge and the physical edge (physical surface bounds in all setups)
        const LocalRectangle a = *e.activeArea;
        if (b.max().x() > a.max.x() + 0.002) {
          const auto c = clusterAt(e, {0.5 * (a.max.x() + b.max().x()), mid.y(), 0}, cov, s.q);
          BOOST_TEST(surfMapper.map(c, gctx).flags == kFlagNone);
          BOOST_TEST(activeMapper.map(c, gctx).flags == kFlagOutsideBounds);
          ++nActiveOnly;
        }
        const auto ca = clusterAt(e, {0.5 * (a.min.x() + a.max.x()), 0.5 * (a.min.y() + a.max.y()), 0}, cov, s.q);
        BOOST_TEST(activeMapper.map(ca, gctx).flags == kFlagNone);
      }
    }
  }
  std::cout << std::format("outside_bounds_flag: {} sensor checks between active and physical edge\n", nActiveOnly);
  BOOST_TEST(nActiveOnly > 0u);
}

// ------------------------------------------------------------------ unknown sensor, drop policy, stats
BOOST_AUTO_TEST_CASE(unknown_sensor_and_drop_policy) {
  auto ss = setups();
  if (ss.empty()) return;
  for (const auto& s : ss) {
    BOOST_TEST_CONTEXT(s.name) {
      const SensorEntry& e = s.lookup->entries().front();
      const Frame3 f = axes(*e.surface);
      const auto& b = rect(*e.surface);
      const Acts::Vector2 mid = 0.5 * (b.min() + b.max());
      const auto cov = stripCov(f, 1e-4, 225, 0);

      std::vector<StripCluster> cl;
      cl.push_back(clusterAt(e, {mid.x(), mid.y(), 0}, cov, s.q, 0));                // good
      cl.push_back(clusterAt(e, {mid.x(), mid.y(), 0.05}, cov, s.q, 1));             // off-plane
      cl.push_back(clusterAt(e, {b.max().x() + 1, mid.y(), 0}, cov, s.q, 2));        // outside
      StripCluster unk = clusterAt(e, {mid.x(), mid.y(), 0}, cov, s.q, 3);
      unk.cellId = HpsCellId{.system = 1, .layer = 15, .module = 7, .side = 1, .strip = 3}.encode();
      cl.push_back(unk);                                                              // unknown
      StripCluster bad = clusterAt(e, {mid.x(), mid.y(), 0}, Acts::SquareMatrix3::Zero(), s.q, 4);
      cl.push_back(bad);                                                              // var = 0
      StripCluster both = clusterAt(e, {b.max().x() + 1, mid.y(), 0.05}, cov, s.q, 5);
      cl.push_back(both);                                                             // off-plane + outside

      HpsMeasurementMapper::Config cfg = baseConfig(s);
      // single-cluster flags
      HpsMeasurementMapper m0(cfg, s.lookup);
      const auto mu = m0.map(unk, gctx);
      BOOST_TEST(mu.flags == kFlagUnknownSensor);
      BOOST_TEST(mu.geoId.value() == 0u);
      BOOST_TEST(m0.map(bad, gctx).flags == kFlagBadVariance);
      BOOST_TEST(m0.map(both, gctx).flags == (kFlagOffPlane | kFlagOutsideBounds));

      // default policy: drop unknown-sensor and bad-variance, keep the geometry-quality flags
      MapperStats st;
      auto out = m0.mapAll(cl, gctx, &st);
      std::vector<std::size_t> idx;
      for (const auto& m : out) idx.push_back(m.index);
      BOOST_TEST(idx == (std::vector<std::size_t>{0, 1, 2, 5}), boost::test_tools::per_element());
      BOOST_TEST(st.nInput == 6u);
      BOOST_TEST(st.nOutput == 4u);
      BOOST_TEST(st.nDropped == 2u);
      BOOST_TEST(st.nUnknownSensor == 1u);
      BOOST_TEST(st.nOffPlane == 2u);
      BOOST_TEST(st.nOutsideBounds == 2u);
      BOOST_TEST(st.nBadVariance == 1u);
      HPSACTS_CHECK_ABS(st.maxAbsW, 0.05, 1e-9);
      BOOST_TEST(st.maxAbsWSensor == e.sensorId);
      BOOST_TEST(st.perSensor.size() == 1u);
      BOOST_TEST(st.perSensor.at(e.sensorId) == 5u);

      // keep everything
      cfg.dropMask = kFlagNone;
      MapperStats st2;
      out = HpsMeasurementMapper(cfg, s.lookup).mapAll(cl, gctx, &st2);
      BOOST_TEST(out.size() == 6u);
      BOOST_TEST(out[3].flags == kFlagUnknownSensor);
      BOOST_TEST(st2.nDropped == 0u);

      // drop every flagged cluster
      cfg.dropMask = kFlagUnknownSensor | kFlagOffPlane | kFlagOutsideBounds | kFlagBadVariance;
      MapperStats st3;
      out = HpsMeasurementMapper(cfg, s.lookup).mapAll(cl, gctx, &st3);
      BOOST_REQUIRE(out.size() == 1u);
      BOOST_TEST(out[0].index == 0u);
      BOOST_TEST(st3.nDropped == 5u);

      // drop only off-plane
      cfg.dropMask = kFlagOffPlane;
      out = HpsMeasurementMapper(cfg, s.lookup).mapAll(cl, gctx);
      BOOST_TEST(out.size() == 4u);  // 0, 2, 3, 4

      // stats accumulate
      st += st3;
      BOOST_TEST(st.nInput == 12u);
      BOOST_TEST(st.nDropped == 7u);
      BOOST_TEST(st.perSensor.at(e.sensorId) == 10u);
    }
  }
}

BOOST_AUTO_TEST_CASE(config_validation) {
  auto lookup = std::make_shared<SensorLookup>();
  HpsMeasurementMapper::Config cfg;
  cfg.detToGlobal = 2 * Acts::RotationMatrix3::Identity();
  BOOST_CHECK_THROW(HpsMeasurementMapper(cfg, lookup), std::invalid_argument);
  cfg.detToGlobal = -Acts::RotationMatrix3::Identity();  // reflection
  BOOST_CHECK_THROW(HpsMeasurementMapper(cfg, lookup), std::invalid_argument);
  cfg.detToGlobal = Acts::RotationMatrix3::Identity();
  cfg.planeTolerance = -1;
  BOOST_CHECK_THROW(HpsMeasurementMapper(cfg, lookup), std::invalid_argument);
  BOOST_CHECK_THROW(HpsMeasurementMapper(HpsMeasurementMapper::Config{}, nullptr), std::invalid_argument);
}

// ------------------------------------------------------------------ covariance
BOOST_AUTO_TEST_CASE(covariance_projection) {
  // per sensor of the real geometry: C = su2 uu^T + sv2 vv^T + eps ww^T -> var = su2
  auto ss = setups();
  std::mt19937_64 rng(2);
  for (const auto& s : ss) {
    HpsMeasurementMapper::Config cfg = baseConfig(s);
    HpsMeasurementMapper mapper(cfg, s.lookup);
    for (const auto& e : s.lookup->entries()) {
      const Frame3 f = axes(*e.surface);
      for (double su2 : {1e-6, 2.5e-4, 1.0}) {
        for (double sv2 : {0.0, 225.0, 1e4}) {
          for (double eps : {0.0, 1e-3, 10.0}) {
            const auto m = mapper.map(clusterAt(e, {0, 0, 0}, stripCov(f, su2, sv2, eps), s.q), gctx);
            BOOST_TEST_CONTEXT(s.name << " sensor " << e.sensorId << " su2 " << su2 << " sv2 " << sv2 << " eps " << eps) {
              // relative 1e-9, plus double rounding of the large v/w terms when C is built
              HPSACTS_CHECK_ABS(m.varLoc0, su2, 1e-9 * su2 + 1e-14 * (sv2 + eps));
            }
          }
        }
      }
    }
  }

  // toy surface, random non-diagonal C (det frame) and random detToGlobal: var = a^T (R C R^T) a
  for (int k = 0; k < 1000; ++k) {
    Acts::Transform3 t = Acts::Transform3::Identity();
    t.linear() = T::randomRotation(rng);
    t.translation() = Acts::Vector3(std::normal_distribution<double>(0, 100)(rng), 3, -7);
    auto surf = Acts::Surface::makeShared<Acts::PlaneSurface>(
        t, std::make_shared<Acts::RectangleBounds>(Acts::Vector2(-50, -50), Acts::Vector2(50, 50)));
    auto lookup = std::make_shared<SensorLookup>();
    lookup->add({513, surf.get(), {}, std::nullopt}, surf);
    HpsMeasurementMapper::Config cfg;
    const Acts::RotationMatrix3 rg = T::randomRotation(rng);
    cfg.detToGlobal = rg;
    HpsMeasurementMapper mapper(cfg, lookup);

    Acts::SquareMatrix3 a = Acts::SquareMatrix3::Random();
    const Acts::SquareMatrix3 cdet = a * a.transpose() + 1e-3 * Acts::SquareMatrix3::Identity();
    StripCluster c;
    c.cellId = cellOn(513);
    c.globalPos = rg.transpose() * t.translation();
    c.globalCov = cdet;
    const auto m = mapper.map(c, gctx);
    const Acts::Vector3 uAxis = t.linear().col(0);
    const double expect = uAxis.dot(rg * cdet * rg.transpose() * uAxis);
    // the same number computed in the detector frame: the u axis rotated back
    const Acts::Vector3 uDet = rg.transpose() * uAxis;
    const double expectDet = uDet.dot(cdet * uDet);
    BOOST_TEST_CONTEXT("toy " << k) {
      BOOST_REQUIRE(m.flags == kFlagNone);
      BOOST_TEST(m.varLoc0 == expect, boost::test_tools::tolerance(1e-9));
      BOOST_TEST(m.varLoc0 == expectDet, boost::test_tools::tolerance(1e-9));
      HPSACTS_CHECK_ABS(m.w, 0.0, 1e-9);
    }
  }
}

// ------------------------------------------------------------------ frame rotation
namespace {
MappedMeasurement mapOnToy(const Acts::Transform3& placement, const Acts::RotationMatrix3& detToGlobal,
                           const StripCluster& c) {
  auto surf = Acts::Surface::makeShared<Acts::PlaneSurface>(
      placement, std::make_shared<Acts::RectangleBounds>(Acts::Vector2(-20, -50), Acts::Vector2(20, 50)));
  auto lookup = std::make_shared<SensorLookup>();
  lookup->add({513, surf.get(), Acts::GeometryIdentifier().withVolume(2).withSensitive(1), std::nullopt}, surf);
  HpsMeasurementMapper::Config cfg;
  cfg.detToGlobal = detToGlobal;
  cfg.planeTolerance = 10;  // the test points are off the plane on purpose
  return HpsMeasurementMapper(cfg, lookup).map(c, gctx);
}
}  // namespace

BOOST_AUTO_TEST_CASE(frame_rotation_invariance) {
  // Surface placed with T0 in the "detector" frame; the same surface rotated by R (placement R T0)
  // with detToGlobal = R must give the same loc0, loc1, w, var(loc0) for the same detector-frame input.
  std::mt19937_64 rng(3);
  std::vector<Acts::RotationMatrix3> rots = {T::detToTrk()};
  for (int i = 0; i < 200; ++i) rots.push_back(T::randomRotation(rng));
  double maxDiff = 0, maxDiffTrk = 0, minDiffWrong = 1e300;
  for (std::size_t ir = 0; ir < rots.size(); ++ir) {
    const auto& r = rots[ir];
    Acts::Transform3 t0 = Acts::Transform3::Identity();
    t0.linear() = T::randomRotation(rng);
    t0.translation() = Acts::Vector3(10, -20, 300 + ir);
    Acts::Transform3 t1 = Acts::Transform3::Identity();
    t1.linear() = r * t0.linear();
    t1.translation() = r * t0.translation();

    StripCluster c;
    c.cellId = cellOn(513);
    const Acts::Vector3 local(std::uniform_real_distribution<double>(-15, 15)(rng),
                              std::uniform_real_distribution<double>(-40, 40)(rng),
                              std::uniform_real_distribution<double>(-2, 2)(rng));
    c.globalPos = t0 * local;  // detector frame
    Acts::SquareMatrix3 a = Acts::SquareMatrix3::Random();
    c.globalCov = a * a.transpose();

    const auto m0 = mapOnToy(t0, Acts::RotationMatrix3::Identity(), c);
    const auto m1 = mapOnToy(t1, r, c);
    // equivalently: input already rotated into the global frame, identity in the mapper
    StripCluster cr = c;
    cr.globalPos = r * c.globalPos;
    cr.globalCov = r * c.globalCov * r.transpose();
    const auto m2 = mapOnToy(t1, Acts::RotationMatrix3::Identity(), cr);

    const double d = std::max({std::abs(m1.loc0 - m0.loc0), std::abs(m1.loc1 - m0.loc1), std::abs(m1.w - m0.w),
                               std::abs(m1.varLoc0 - m0.varLoc0) / m0.varLoc0, std::abs(m2.loc0 - m0.loc0),
                               std::abs(m2.loc1 - m0.loc1), std::abs(m2.w - m0.w),
                               std::abs(m2.varLoc0 - m0.varLoc0) / m0.varLoc0});
    maxDiff = std::max(maxDiff, d);
    if (ir == 0) maxDiffTrk = d;
    HPSACTS_CHECK_ABS(m0.loc0, local.x(), 1e-9);
    HPSACTS_CHECK_ABS(m0.loc1, local.y(), 1e-9);
    HPSACTS_CHECK_ABS(m0.w, local.z(), 1e-9);
    BOOST_TEST(m1.geoId == m0.geoId);
    // negative control: the rotated surface without the rotation in the mapper is wrong
    const auto wrong = mapOnToy(t1, Acts::RotationMatrix3::Identity(), c);
    minDiffWrong = std::min(minDiffWrong, std::abs(wrong.loc0 - m0.loc0) + std::abs(wrong.loc1 - m0.loc1) +
                                              std::abs(wrong.w - m0.w));
  }
  std::cout << std::format(
      "frame_rotation_invariance: {} rotations, max diff {:.2g} (det->trk: {:.2g}); without detToGlobal min diff "
      "{:.3g} mm\n",
      rots.size(), maxDiff, maxDiffTrk, minDiffWrong);
  BOOST_TEST(maxDiff < 1e-9);
  BOOST_TEST(maxDiffTrk < 1e-9);
  BOOST_TEST(minDiffWrong > 1.0);
}
