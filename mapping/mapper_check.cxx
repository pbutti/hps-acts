// mapper_check: map the hps-java strip clusters of an slcio file onto an exported SVT geometry and print
// the mapper statistics (per flag, per sensor, max |w|) and the KalmanFullTracks hit -> cluster matching.
//
// Usage: mapper_check <geometry.json> <file.slcio> [nEvents] [options]
//   --tracking-geometry      use the built tracking geometry (default: standalone sensor surfaces)
//   --frame <trk|det>        global frame of the geometry (default trk, the hps-acts default)
//   --plane-tol <mm>         off-plane tolerance (default 0.005)
//   --bounds-tol <mm>        bounds tolerance (default 0)
//   --active                 check the active area instead of the surface bounds
//   --clusters <name>        cluster collection (default StripClusterer_SiTrackerHitStrip1D)
//   --tracks <name>          track collection (default KalmanFullTracks)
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
#include <cmath>
#include <format>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace hpsacts;

int main(int argc, char** argv) {
  std::vector<std::string> pos;
  bool useTg = false, active = false;
  Frame frame = Frame::Tracking;
  double planeTol = 0.005, boundsTol = 0;
  std::string clusterCol = "StripClusterer_SiTrackerHitStrip1D", trackCol = "KalmanFullTracks";
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument(a + " needs a value");
      return argv[++i];
    };
    if (a == "--tracking-geometry") useTg = true;
    else if (a == "--active") active = true;
    else if (a == "--frame") frame = parseFrame(next());
    else if (a == "--plane-tol") planeTol = std::stod(next());
    else if (a == "--bounds-tol") boundsTol = std::stod(next());
    else if (a == "--clusters") clusterCol = next();
    else if (a == "--tracks") trackCol = next();
    else pos.push_back(a);
  }
  if (pos.size() < 2) {
    std::cerr << "usage: mapper_check <geometry.json> <file.slcio> [nEvents] [--tracking-geometry] [--frame trk|det] [--plane-tol mm] "
                 "[--bounds-tol mm] [--active] [--clusters name] [--tracks name]\n";
    return 1;
  }
  const long nMax = pos.size() > 2 ? std::stol(pos[2]) : -1;
  const auto t0 = std::chrono::steady_clock::now();
  const auto gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();

  const SvtSpec spec = readSvtJson(pos[0]);  // detector frame
  std::shared_ptr<HpsTrackingGeometry> tg;
  std::shared_ptr<const SensorLookup> lookup;
  if (useTg) {
    BuildOptions opt;
    opt.frame = frame;
    tg = std::make_shared<HpsTrackingGeometry>(buildTrackingGeometry(spec, gctx, opt));
    lookup = std::make_shared<SensorLookup>(SensorLookup::fromTrackingGeometry(*tg));
  } else {
    lookup = std::make_shared<SensorLookup>(SensorLookup::fromSpec(toFrame(spec, frame)));
  }
  const auto q = lookup->frameRotation(spec, gctx);
  if (!q) {
    std::cerr << "the lookup's surfaces are not one global rotation of the JSON sensors\n";
    return 2;
  }
  HpsMeasurementMapper::Config cfg;  // detToGlobal: from the lookup (detToFrame of its frame)
  cfg.planeTolerance = planeTol;
  cfg.boundsTolerance = boundsTol;
  cfg.boundsCheck = active ? HpsMeasurementMapper::BoundsCheck::ActiveArea : HpsMeasurementMapper::BoundsCheck::Surface;
  cfg.dropMask = kFlagNone;
  HpsMeasurementMapper mapper(cfg, lookup);
  if ((mapper.detToGlobal() - *q).norm() > 1e-12) {
    std::cerr << "the mapper's detToGlobal does not match the surfaces' frame\n";
    return 2;
  }
  std::cout << std::format("geometry {} ({} sensors, {}, {} frame)\n", spec.detector, lookup->size(),
                           useTg ? "tracking geometry" : "standalone sensors", frameName(frame));

  std::unique_ptr<IO::LCReader> rd(IOIMPL::LCFactory::getInstance()->createLCReader());
  rd->open(pos[1]);
  MapperStats stats;
  struct PerSensor {
    std::size_t n = 0, nOut = 0;
    double maxW = 0;
  };
  std::map<std::int64_t, PerSensor> perSensor;
  std::size_t nEvents = 0, nTracks = 0, nTrackHits = 0, nTrackHitsUnmatched = 0, nTrackHitsFlagged = 0;
  std::size_t nEventsNoClusters = 0;
  while (EVENT::LCEvent* evt = rd->readNextEvent()) {
    ++nEvents;
    const EVENT::LCCollection* clusters = nullptr;
    try {
      clusters = evt->getCollection(clusterCol);
    } catch (const lcio::DataNotAvailableException&) {
      ++nEventsNoClusters;
    }
    std::vector<MappedMeasurement> meas;
    if (clusters) {
      const auto cl = readStripClusters(*clusters);
      meas = mapper.mapAll(cl, gctx, &stats);
      for (const auto& m : meas) {
        if (m.flags & kFlagUnknownSensor) continue;
        auto& p = perSensor[m.sensorId];
        ++p.n;
        p.nOut += (m.flags & kFlagOutsideBounds) != 0;
        p.maxW = std::max(p.maxW, std::abs(m.w));
      }
      try {
        const auto* tracks = evt->getCollection(trackCol);
        for (const auto& idx : trackClusterIndices(*tracks, *clusters)) {
          ++nTracks;
          for (int i : idx) {
            ++nTrackHits;
            if (i < 0) ++nTrackHitsUnmatched;
            else if (meas.at(i).flags != kFlagNone) ++nTrackHitsFlagged;
          }
        }
      } catch (const lcio::DataNotAvailableException&) {
      }
    }
    if (nMax > 0 && static_cast<long>(nEvents) >= nMax) break;
  }
  rd->close();

  std::map<std::int64_t, std::string> nameOf;
  for (const auto& s : spec.sensors) nameOf[s.sensorId] = s.name;
  std::cout << std::format("{:>8} {:<40} {:>7} {:>8} {:>10}\n", "sensorId", "name", "nClus", "nOutside", "max|w|mm");
  for (const auto& [id, p] : perSensor) {
    std::cout << std::format("{:>8} {:<40} {:>7} {:>8} {:>10.3g}\n", id, nameOf[id], p.n, p.nOut, p.maxW);
  }
  std::cout << std::format("events {} (without '{}': {})\n", nEvents, clusterCol, nEventsNoClusters);
  std::cout << "clusters: " << stats.summary() << "\n";
  std::cout << std::format("tracks '{}': {}  hits {}  not in '{}': {}  on flagged clusters: {}\n", trackCol, nTracks,
                           nTrackHits, clusterCol, nTrackHitsUnmatched, nTrackHitsFlagged);
  std::cout << std::format("time {:.2f} s\n",
                           std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  return 0;
}
