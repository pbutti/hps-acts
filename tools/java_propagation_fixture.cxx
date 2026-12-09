// Fixture generator of tests/test_java_propagation: selected hps-java KalmanFullTracks of a recon slcio, written as
// text (all track states with full float precision, %.9g, plus the matched MCParticle).
//
//   java_propagation_fixture <recon.slcio> <out.txt> [maxEvents]
//
// The output belongs in tests/data/ (gitignored: the slcio is from an unreleased detector, v10-dev). The test finds
// it through the CMake cache variable HPSACTS_TEST_JAVAPROP_FIXTURE.
//
// Selection (deterministic, file order): for each hole category (nohole, inner, outer, both = inner and outer holes)
// x half (top, bottom) x momentum bin (p < 1.5, 1.5-3, > 3 GeV) the first track; plus the first mis-reconstructed
// track (charge -sign(omega) != MC charge, or |pT/pT_MC - 1| > 0.3) as a negative case. Inner/outer holes: Java site
// states (AtOther) before AtFirstHit / after AtLastHit. A track with an incomplete state list is skipped.
//
// Format (one record per track; "#" lines are comments):
//   T <event index> <event number> <track index> <category> <chi2> <ndf> <nHits> <hasMc> <qMc>
//     <pMc_x pMc_y pMc_z> <vMc_x vMc_y vMc_z>                     (MC in the tracking frame, GeV and mm)
//   S <location> <d0 phi0 omega z0 tanLambda> <bLocal [T]> <ref_x ref_y ref_z> <cov[15], LCIO lower triangle>
//   ...
//   E
// Built with the hps-acts apps (same patched LCIO reader as the library: bLocal comes from TrackStateImpl).
#include "hpsacts/HpsTrackStateLocation.h"

#include <EVENT/LCCollection.h>
#include <EVENT/LCEvent.h>
#include <EVENT/LCRelation.h>
#include <EVENT/MCParticle.h>
#include <EVENT/Track.h>
#include <EVENT/TrackState.h>
#include <IMPL/TrackStateImpl.h>
#include <IO/LCReader.h>
#include <IOIMPL/LCFactory.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace {

using hpsacts::toLcio;
using L = hpsacts::TrackStateLocation;
constexpr int kAtOther = toLcio(L::AtOther), kAtPerigee = toLcio(L::AtPerigee), kAtTarget = toLcio(L::AtTarget),
              kAtFirstHit = toLcio(L::AtFirstHit), kAtLastHit = toLcio(L::AtLastHit),
              kAtCalorimeter = toLcio(L::AtCalorimeter);

struct Candidate {
  std::string category;
  bool top = false;
  double p = 0;
  bool misreco = false;
};

Candidate classify(const EVENT::Track* t, const EVENT::MCParticle* mc, bool& complete) {
  Candidate c;
  std::vector<const EVENT::TrackState*> sites;
  const EVENT::TrackState* perigee = nullptr;
  std::set<int> locs;
  for (const auto* ts : t->getTrackStates()) {
    const int l = ts->getLocation();
    locs.insert(l);
    if (l == kAtPerigee) perigee = ts;
    if (l == kAtOther || l == kAtFirstHit || l == kAtLastHit) sites.push_back(ts);
  }
  complete = perigee && locs.count(kAtTarget) && locs.count(kAtCalorimeter) && locs.count(kAtFirstHit) &&
             locs.count(kAtLastHit);
  if (!complete) return c;
  std::sort(sites.begin(), sites.end(),
            [](auto* a, auto* b) { return a->getReferencePoint()[0] < b->getReferencePoint()[0]; });
  int iFirst = -1, iLast = -1;
  for (size_t k = 0; k < sites.size(); ++k) {
    if (sites[k]->getLocation() == kAtFirstHit) iFirst = static_cast<int>(k);
    if (sites[k]->getLocation() == kAtLastHit) iLast = static_cast<int>(k);
  }
  const bool inner = iFirst > 0, outer = iLast + 1 < static_cast<int>(sites.size());
  c.category = inner && outer ? "both" : inner ? "inner" : outer ? "outer" : "nohole";
  c.top = sites.front()->getReferencePoint()[2] > 0;
  const auto* impl = dynamic_cast<const IMPL::TrackStateImpl*>(perigee);
  const double bLocal = impl ? impl->getBLocal() : 0;
  const double pt = 0.299792458e-3 * bLocal / std::abs(perigee->getOmega());
  c.p = pt * std::sqrt(1 + perigee->getTanLambda() * perigee->getTanLambda());
  if (mc) {
    const double q = perigee->getOmega() > 0 ? -1. : 1.;  // HPS: q = -sign(omega)
    const double* pm = mc->getMomentum();
    c.misreco = q != mc->getCharge() || std::abs(pt / std::hypot(pm[0], pm[2]) - 1) > 0.3;  // pT: det x, z
  }
  return c;
}

void write(std::FILE* f, long iev, const EVENT::LCEvent* ev, int it, const EVENT::Track* t, const EVENT::MCParticle* mc,
           const std::string& category) {
  double q = 0, p[3] = {0, 0, 0}, v[3] = {0, 0, 0};
  if (mc) {
    q = mc->getCharge();
    for (int k = 0; k < 3; ++k) {
      p[k] = mc->getMomentum()[k];
      v[k] = mc->getVertex()[k];
    }
  }
  // detector -> tracking frame: (x, y, z)_trk = (z, x, y)_det
  std::fprintf(f, "T %ld %d %d %s %.9g %d %zu %d %.9g %.9g %.9g %.9g %.9g %.9g %.9g\n", iev, ev->getEventNumber(), it,
               category.c_str(), t->getChi2(), t->getNdf(), t->getTrackerHits().size(), mc ? 1 : 0, q, p[2], p[0],
               p[1], v[2], v[0], v[1]);
  for (const auto* ts : t->getTrackStates()) {
    const auto* impl = dynamic_cast<const IMPL::TrackStateImpl*>(ts);
    const float* r = ts->getReferencePoint();
    std::fprintf(f, "S %d %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g", ts->getLocation(), ts->getD0(), ts->getPhi(),
                 ts->getOmega(), ts->getZ0(), ts->getTanLambda(), impl ? impl->getBLocal() : 0.f, r[0], r[1], r[2]);
    for (float c : ts->getCovMatrix()) std::fprintf(f, " %.9g", c);
    std::fprintf(f, "\n");
  }
  std::fprintf(f, "E\n");
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <recon.slcio> <out.txt> [maxEvents]\n", argv[0]);
    return 2;
  }
  const long maxEvents = argc > 3 ? std::stol(argv[3]) : -1;
  std::unique_ptr<IO::LCReader> rd(IOIMPL::LCFactory::getInstance()->createLCReader());
  rd->open(argv[1]);
  std::FILE* f = std::fopen(argv[2], "w");
  if (!f) {
    std::fprintf(stderr, "cannot write %s\n", argv[2]);
    return 1;
  }
  std::fprintf(f, "# java_propagation_fixture v1 from %s\n", argv[1]);
  std::fprintf(f, "# T event eventNumber track category chi2 ndf nHits hasMc qMc pMc[3] vMc[3] (tracking frame)\n");
  std::fprintf(f, "# S location d0 phi0 omega z0 tanLambda bLocal ref[3] cov[15]\n");
  std::set<std::string> taken;
  bool misrecoTaken = false;
  long iev = 0, nWritten = 0;
  while (auto* ev = rd->readNextEvent()) {
    if (maxEvents >= 0 && iev >= maxEvents) break;
    auto col = [&](const char* n) -> EVENT::LCCollection* {
      try {
        return ev->getCollection(n);
      } catch (...) {
        return nullptr;
      }
    };
    if (auto* trks = col("KalmanFullTracks")) {
      std::map<EVENT::LCObject*, EVENT::MCParticle*> trk2mc;
      if (auto* rel = col("KalmanFullTracksToMCParticleRelations"))
        for (int i = 0; i < rel->getNumberOfElements(); ++i) {
          auto* r = static_cast<EVENT::LCRelation*>(rel->getElementAt(i));
          trk2mc[r->getFrom()] = dynamic_cast<EVENT::MCParticle*>(r->getTo());
        }
      for (int it = 0; it < trks->getNumberOfElements(); ++it) {
        auto* t = static_cast<EVENT::Track*>(trks->getElementAt(it));
        auto m = trk2mc.find(t);
        const EVENT::MCParticle* mc = m == trk2mc.end() ? nullptr : m->second;
        bool complete = false;
        const Candidate c = classify(t, mc, complete);
        if (!complete) continue;
        std::string key;
        if (c.misreco) {
          if (misrecoTaken) continue;
          misrecoTaken = true;
          key = "misreco_" + c.category + (c.top ? "_top" : "_bot");
        } else {
          key = c.category + (c.top ? "_top" : "_bot") + (c.p < 1.5 ? "_lowp" : c.p < 3 ? "_midp" : "_highp");
          if (!taken.insert(key).second) continue;
        }
        write(f, iev, ev, it, t, mc, key);
        ++nWritten;
      }
    }
    ++iev;
  }
  rd->close();
  std::fclose(f);
  std::printf("java_propagation_fixture: %ld events, %ld tracks written to %s\n", iev, nWritten, argv[2]);
  return nWritten > 0 ? 0 : 1;
}
