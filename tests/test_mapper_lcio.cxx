// Data test on an hps-java recon slcio read with the C++ LCIO API:
//  - clusters (StripClusterer_SiTrackerHitStrip1D) -> StripCluster (position, lower-triangle covariance,
//    cellID of getRawHits()[0]) -> mapper, on standalone sensors of the exported geometry;
//  - for the events of the exporter's *_hits.jsonl, match clusters by (event, index) and compare
//    loc0 with local[0] and var(loc0) with local_cov_uu;
//  - all clusters mapped, none off the plane; every KalmanFullTracks hit is a cluster of the collection.
// Options: --geometry --hits --slcio --events N (-1 = whole file)
//          --mismatched 1: negative test, the clusters were made with another detector than the JSON's:
//          they must be flagged off-plane (w still compared with the exporter's local[2]).
#define BOOST_TEST_MODULE HpsMeasurementMapperLcio
#include "TestUtils.h"

#include "hpsacts/HpsCellId.h"
#include "hpsacts/HpsGeometry.h"
#include "hpsacts/HpsLcioClusters.h"
#include "hpsacts/HpsMeasurementMapper.h"
#include "hpsacts/HpsSensorLookup.h"

#include <EVENT/LCCollection.h>
#include <EVENT/LCEvent.h>
#include <EVENT/Track.h>
#include <EVENT/TrackerHit.h>
#include <IO/LCReader.h>
#include <IOIMPL/LCFactory.h>
#include <lcio.h>

#include <chrono>
#include <format>
#include <map>
#include <set>

using namespace hpsacts;
namespace T = hpsacts::test;

namespace {
const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
}

BOOST_AUTO_TEST_CASE(lcio_clusters_and_tracks) {
  const std::string geo = T::option("geometry"), hits = T::option("hits"), slcio = T::option("slcio");
  const long nMax = std::stol(T::option("events", "-1"));
  if (T::skipIfMissing(geo, "geometry json") || T::skipIfMissing(slcio, "slcio file")) return;
  const bool mismatched = T::option("mismatched", "0") == "1";
  const bool haveJsonl = !T::skipIfMissing(hits, "hits jsonl (jsonl comparison skipped)");
  const auto t0 = std::chrono::steady_clock::now();

  const SvtSpec spec = readSvtJson(geo);
  std::map<int, nlohmann::json> jsonlEvents;
  if (haveJsonl) {
    for (auto& ev : T::readJsonl(hits)) {
      const int e = ev.at("event").get<int>();
      BOOST_REQUIRE_MESSAGE(!jsonlEvents.contains(e), "event " << e << " twice in the jsonl");
      jsonlEvents.emplace(e, std::move(ev));
    }
  }

  // detector-frame standalone sensors, and the same in the tracking frame (rotated here)
  SvtSpec rot = spec;
  for (auto& x : rot.sensors) {
    x.translation = T::detToTrk() * x.translation;
    x.rotation = T::detToTrk() * x.rotation;
  }
  HpsMeasurementMapper::Config cfg;
  cfg.dropMask = kFlagNone;  // keep everything: output i = cluster i
  const HpsMeasurementMapper mapDet(cfg, std::make_shared<SensorLookup>(SensorLookup::fromSpec(spec)));
  cfg.detToGlobal = T::detToTrk();
  const HpsMeasurementMapper mapTrk(cfg, std::make_shared<SensorLookup>(SensorLookup::fromSpec(rot)));
  // the real tracking geometry, tracking frame (default build) and detector frame; the mappers use the
  // lookup's default rotation (detToFrame(tg.frame))
  cfg.detToGlobal.reset();
  const auto tgT = std::make_shared<HpsTrackingGeometry>(buildTrackingGeometry(spec, gctx));
  BuildOptions optD;
  optD.frame = Frame::Detector;
  const auto tgD = std::make_shared<HpsTrackingGeometry>(buildTrackingGeometry(spec, gctx, optD));
  BOOST_REQUIRE(tgT->frame == Frame::Tracking);
  const HpsMeasurementMapper mapTgT(cfg, std::make_shared<SensorLookup>(SensorLookup::fromTrackingGeometry(*tgT)));
  const HpsMeasurementMapper mapTgD(cfg, std::make_shared<SensorLookup>(SensorLookup::fromTrackingGeometry(*tgD)));
  BOOST_TEST((mapTgT.detToGlobal() - T::detToTrk()).norm() < 1e-12);
  BOOST_TEST((mapTgD.detToGlobal() - Acts::RotationMatrix3::Identity()).norm() < 1e-12);
  MapperStats statsTgT, statsTgD;
  std::size_t nBadGeoId = 0, nGeoIdTrkVsDet = 0;
  double maxTgVsStandalone = 0, maxDuTg = 0, maxDvarTg = 0;

  std::unique_ptr<IO::LCReader> rd(IOIMPL::LCFactory::getInstance()->createLCReader());
  rd->open(slcio);

  MapperStats statsDet, statsTrk;
  std::size_t nEvents = 0, nClusters = 0, nCellFromRaw = 0, nJsonlEvents = 0, nJsonlHits = 0;
  std::size_t nTracks = 0, nTrackHits = 0, nTrackHitsUnmatched = 0, nTrackHitsFlagged = 0;
  double maxDu = 0, maxDw = 0, maxDvar = 0, maxDvarAlt = 0, maxDpos = 0, maxDetTrk = 0;
  std::set<std::string> unmatchedTypes;
  std::map<int, std::size_t> nStripsHist;

  while (EVENT::LCEvent* evt = rd->readNextEvent()) {
    ++nEvents;
    const EVENT::LCCollection* col = nullptr;
    try {
      col = evt->getCollection("StripClusterer_SiTrackerHitStrip1D");
    } catch (const lcio::DataNotAvailableException&) {
    }
    BOOST_REQUIRE_MESSAGE(col != nullptr, "event " << evt->getEventNumber() << " has no cluster collection");
    const auto cl = readStripClusters(*col);
    nClusters += cl.size();
    for (int i = 0; i < col->getNumberOfElements(); ++i) {
      auto* h = dynamic_cast<const EVENT::TrackerHit*>(col->getElementAt(i));
      nCellFromRaw += (h->getCellID0() == 0 && h->getCellID1() == 0);
    }
    const auto md = mapDet.mapAll(cl, gctx, &statsDet);
    const auto mt = mapTrk.mapAll(cl, gctx, &statsTrk);
    const auto mgt = mapTgT.mapAll(cl, gctx, &statsTgT);
    const auto mgd = mapTgD.mapAll(cl, gctx, &statsTgD);
    BOOST_REQUIRE(mgt.size() == cl.size() && mgd.size() == cl.size());
    BOOST_REQUIRE(md.size() == cl.size());
    for (std::size_t i = 0; i < md.size(); ++i) {
      BOOST_REQUIRE(md[i].index == i);
      ++nStripsHist[cl[i].nStrips];
      maxDetTrk = std::max({maxDetTrk, std::abs(md[i].loc0 - mt[i].loc0), std::abs(md[i].w - mt[i].w),
                            std::abs(md[i].varLoc0 - mt[i].varLoc0) / md[i].varLoc0});
      for (const auto* o : {&mgt[i], &mgd[i]}) {
        maxTgVsStandalone = std::max({maxTgVsStandalone, std::abs(md[i].loc0 - o->loc0), std::abs(md[i].w - o->w),
                                      std::abs(md[i].varLoc0 - o->varLoc0) / md[i].varLoc0});
      }
      nGeoIdTrkVsDet += mgt[i].geoId != mgd[i].geoId;
      const HpsSensorElement* el = tgT->findBySensorId(mgt[i].sensorId);
      if (el == nullptr || el->surface().geometryId() != mgt[i].geoId ||
          mgt[i].geoId.volume() != static_cast<std::uint64_t>(el->spec().moduleLayer() + 1)) {
        ++nBadGeoId;
      }
    }

    // exporter jsonl: same event, same cluster order?
    if (auto it = jsonlEvents.find(evt->getEventNumber()); it != jsonlEvents.end()) {
      ++nJsonlEvents;
      const auto& jh = it->second.at("hits");
      BOOST_REQUIRE_EQUAL(jh.size(), cl.size());
      for (std::size_t i = 0; i < cl.size(); ++i) {
        const auto& h = jh.at(i);
        // identity of the cluster: index, raw-hit cell ID and global position (copied, so exact)
        BOOST_REQUIRE_EQUAL(h.at("index").get<std::size_t>(), i);
        BOOST_REQUIRE_EQUAL(h.at("cell_id").get<std::uint64_t>(), cl[i].cellId);
        maxDpos = std::max(maxDpos, (T::vec3(h.at("global")) - cl[i].globalPos).cwiseAbs().maxCoeff());
        BOOST_REQUIRE_EQUAL(h.at("nstrips").get<int>(), cl[i].nStrips);
        const double uu = h.at("local_cov_uu").get<double>();
        maxDu = std::max(maxDu, std::abs(md[i].loc0 - h.at("local").at(0).get<double>()));
        maxDw = std::max(maxDw, std::abs(md[i].w - h.at("local").at(2).get<double>()));
        maxDvar = std::max(maxDvar, std::abs(md[i].varLoc0 / uu - 1));
        maxDuTg = std::max(maxDuTg, std::abs(mgt[i].loc0 - h.at("local").at(0).get<double>()));
        maxDvarTg = std::max(maxDvarTg, std::abs(mgt[i].varLoc0 / uu - 1));
        // the other packing (upper triangle row by row: xx, xy, xz, yy, yz, zz), for comparison only
        auto* lh = dynamic_cast<const EVENT::TrackerHit*>(col->getElementAt(i));
        const auto& v = lh->getCovMatrix();
        Acts::SquareMatrix3 alt;
        alt << v[0], v[1], v[2], v[1], v[3], v[4], v[2], v[4], v[5];
        StripCluster ca = cl[i];
        ca.globalCov = alt;
        maxDvarAlt = std::max(maxDvarAlt, std::abs(mapDet.map(ca, gctx).varLoc0 / uu - 1));
        ++nJsonlHits;
      }
    }

    // tracks -> cluster indices
    try {
      const auto* tracks = evt->getCollection("KalmanFullTracks");
      const auto idx = trackClusterIndices(*tracks, *col);
      for (int t = 0; t < static_cast<int>(idx.size()); ++t) {
        ++nTracks;
        const auto* trk = dynamic_cast<const EVENT::Track*>(tracks->getElementAt(t));
        for (std::size_t k = 0; k < idx[t].size(); ++k) {
          ++nTrackHits;
          const int i = idx[t][k];
          if (i < 0) {
            ++nTrackHitsUnmatched;
            const auto* h = trk->getTrackerHits()[k];
            unmatchedTypes.insert(h ? std::format("type {} cellID0 {}", h->getType(), h->getCellID0()) : "null");
          } else if (md[i].flags != kFlagNone) {
            ++nTrackHitsFlagged;
          }
        }
      }
    } catch (const lcio::DataNotAvailableException&) {
    }
    if (nMax > 0 && static_cast<long>(nEvents) >= nMax) break;
  }
  rd->close();
  const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

  std::string ns;
  for (const auto& [k, n] : nStripsHist) ns += std::format(" {}:{}", k, n);
  std::cout << std::format("events {}  clusters {} (cellID taken from raw hit: {})  nStrips{}\n", nEvents, nClusters,
                           nCellFromRaw, ns);
  std::cout << "det frame: " << statsDet.summary() << "\n";
  std::cout << "trk frame: " << statsTrk.summary() << "\n";
  std::cout << "tracking geometry (trk frame): " << statsTgT.summary() << "\n";
  std::cout << "tracking geometry (det frame): " << statsTgD.summary() << "\n";
  std::cout << std::format("det vs trk frame (standalone): max diff (loc0, w, rel var) {:.3g}\n", maxDetTrk);
  std::cout << std::format(
      "tracking geometry (trk and det builds) vs standalone(det): max diff (loc0, w, rel var) {:.3g}; geoId: trk "
      "build != det build {}, != findBySensorId surface or volume != module layer + 1: {}\n",
      maxTgVsStandalone, nGeoIdTrkVsDet, nBadGeoId);
  if (haveJsonl) {
    std::cout << std::format(
        "jsonl: events matched {} / {}  hits {}  max|dglobal| {:.3g} mm  max|loc0-local[0]| {:.3g} mm  "
        "max|w-local[2]| {:.3g} mm  max|var/local_cov_uu-1| {:.3g}  (upper-triangle packing would give {:.3g})\n",
        nJsonlEvents, jsonlEvents.size(), nJsonlHits, maxDpos, maxDu, maxDw, maxDvar, maxDvarAlt);
    std::cout << std::format("jsonl vs tracking geometry (trk): max|loc0-local[0]| {:.3g} mm  max|var/local_cov_uu-1| {:.3g}\n",
                             maxDuTg, maxDvarTg);
  }
  std::cout << std::format("tracks {}  hits {}  not in the cluster collection {}  on flagged clusters {}\n", nTracks,
                           nTrackHits, nTrackHitsUnmatched, nTrackHitsFlagged);
  for (const auto& s : unmatchedTypes) std::cout << "  unmatched track hit: " << s << "\n";
  std::cout << std::format("time {:.2f} s\n", dt);

  BOOST_TEST(nEvents > 0u);
  BOOST_TEST(nClusters > 0u);
  BOOST_TEST(nCellFromRaw == nClusters);  // the cluster's own cellID is always 0
  for (const auto* st : {&statsDet, &statsTrk, &statsTgT, &statsTgD}) {
    BOOST_TEST(st->nInput == nClusters);
    BOOST_TEST(st->nUnknownSensor == 0u);
    BOOST_TEST(st->nBadVariance == 0u);
    BOOST_TEST(st->nOutsideBounds == 0u);
    if (mismatched) {
      BOOST_TEST(st->nOffPlane > 0u);
      BOOST_TEST(st->maxAbsW > 0.1);
    } else {
      BOOST_TEST(st->nOffPlane == 0u);
      BOOST_TEST(st->maxAbsW < 1e-6);
    }
  }
  BOOST_TEST(maxDetTrk < 1e-9);
  BOOST_TEST(maxTgVsStandalone < 1e-9);
  BOOST_TEST(nGeoIdTrkVsDet == 0u);
  BOOST_TEST(nBadGeoId == 0u);
  if (haveJsonl && (nMax < 0 || nMax >= static_cast<long>(jsonlEvents.size()))) {
    BOOST_TEST(nJsonlEvents == jsonlEvents.size());
  }
  if (nJsonlHits > 0) {
    BOOST_TEST(maxDpos == 0.0);
    BOOST_TEST(maxDu < 1e-6);
    BOOST_TEST(maxDw < 1e-6);
    BOOST_TEST(maxDvar < 1e-6);
    BOOST_TEST(maxDuTg < 1e-6);
    BOOST_TEST(maxDvarTg < 1e-6);
  }
  BOOST_TEST(nTracks > 0u);
  BOOST_TEST(nTrackHitsUnmatched == 0u);
  if (!mismatched) BOOST_TEST(nTrackHitsFlagged == 0u);
}
