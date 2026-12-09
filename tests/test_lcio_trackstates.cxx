// Data test of the patched C++ LCIO reader on Track/TrackState records written by hps-java (lcsim 4.5, "LCIO v3.0").
// lcsim writes each TrackState as: location, d0, phi, omega, z0, tanLambda, bLocal, cov[15], reference[3]
// (org.lcsim.lcio.SIOTrack.write, bLocal only for version >= 3000). The patch must read bLocal between tanLambda
// and the covariance and keep it in IMPL::TrackStateImpl::getBLocal().
//
// Checks:
//  1. always: every TrackState is an IMPL::TrackStateImpl; KalmanFullTracks states have a positive covariance
//     diagonal and 0 < bLocal <= 1 T; per-layer (AtOther) reference points lie inside the SVT along the beam
//     (tracking frame x_trk); truth tracks have bLocal > 0. Location codes follow lcsim
//     (hpsacts::TrackStateLocation): every KalmanFullTracks track has AtPerigee first, exactly one AtPerigee,
//     AtTarget, AtFirstHit, AtLastHit and AtCalorimeter, at least one AtOther, AtTarget on the AtPerigee plane
//     (x_trk), and x_trk(AtFirstHit) < x_trk(AtLastHit) < x_trk(AtCalorimeter).
//  2. with --reference (dump written by tools/lcsim_trackstate_reference.sh, i.e. read by lcsim itself): every
//     track and TrackState value (location, 5 parameters, bLocal, cov[15], reference[3], chi2, ndf, nStates) is
//     bit-identical to what lcsim reads, and both readers see the same set of tracks and states.
// Options: --slcio file.slcio [--reference trackstates_lcsim.txt] [--events N (-1 = whole file)]
//          --no-blocal 1: the file was converted to LCIO 2.x by tools/lcsim_to_lcio2.py, which drops bLocal;
//          bLocal must then read as 0 and is not compared.
#define BOOST_TEST_MODULE HpsLcioTrackStates
#include "TestUtils.h"

#include "hpsacts/HpsTrackStateLocation.h"

#include <EVENT/LCCollection.h>
#include <EVENT/LCEvent.h>
#include <EVENT/Track.h>
#include <EVENT/TrackState.h>
#include <IMPL/TrackStateImpl.h>
#include <IO/LCReader.h>
#include <IOIMPL/LCFactory.h>
#include <lcio.h>

#include <array>
#include <cstdlib>
#include <map>
#include <memory>
#include <sstream>
#include <tuple>

namespace T = hpsacts::test;
using Loc = hpsacts::TrackStateLocation;
using hpsacts::toLcio;

namespace {

struct RefState {
  int location = 0;
  std::array<float, 6> par{};  // d0 phi omega z0 tanLambda bLocal
  std::array<float, 15> cov{};
  std::array<float, 3> ref{};
};
struct RefTrack {
  int nStates = 0;
  float chi2 = 0;
  int ndf = 0;
};
// (sequential event index, collection, track index[, state index])
using TrackKey = std::tuple<long, std::string, int>;
using StateKey = std::tuple<long, std::string, int, int>;

float toFloat(const std::string& s) { return std::strtof(s.c_str(), nullptr); }

void readReference(const std::string& path, std::map<TrackKey, RefTrack>& tracks,
                   std::map<StateKey, RefState>& states) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::string line;
  while (std::getline(in, line)) {
    std::istringstream is(line);
    std::string tag, coll, tok;
    long seq = 0, evt = 0;
    int it = 0;
    is >> tag >> seq >> evt >> coll >> it;
    if (tag == "T") {
      RefTrack t;
      is >> t.nStates >> tok >> t.ndf;
      t.chi2 = toFloat(tok);
      tracks[{seq, coll, it}] = t;
    } else if (tag == "S") {
      int iState = 0;
      RefState s;
      is >> iState >> s.location;
      for (auto& v : s.par) { is >> tok; v = toFloat(tok); }
      for (auto& v : s.cov) { is >> tok; v = toFloat(tok); }
      for (auto& v : s.ref) { is >> tok; v = toFloat(tok); }
      if (!is) throw std::runtime_error("bad reference line: " + line);
      states[{seq, coll, it, iState}] = s;
    }
  }
}

}  // namespace

BOOST_AUTO_TEST_CASE(lcio_trackstates) {
  const std::string slcio = T::option("slcio"), refPath = T::option("reference");
  const long nMax = std::stol(T::option("events", "-1"));
  const bool noBLocal = T::option("no-blocal", "0") == "1";
  if (T::skipIfMissing(slcio, "slcio file")) return;

  std::map<TrackKey, RefTrack> refTracks;
  std::map<StateKey, RefState> refStates;
  const bool haveRef = !refPath.empty() && std::filesystem::exists(refPath);
  if (haveRef) {
    readReference(refPath, refTracks, refStates);
    std::cout << "lcsim reference: " << refTracks.size() << " tracks, " << refStates.size() << " track states"
              << std::endl;
  } else {
    // not HPSACTS_SKIP: the intrinsic checks below still run
    std::cout << "NOTE: no lcsim reference (" << (refPath.empty() ? "<none given>" : refPath)
              << "), comparison with lcsim skipped" << std::endl;
  }

  std::unique_ptr<IO::LCReader> reader(IOIMPL::LCFactory::getInstance()->createLCReader());
  reader->open(slcio);

  long seq = 0, nTracks = 0, nStates = 0, nMatched = 0, nMissingInRef = 0;
  long nBadImpl = 0, nBadDiag = 0, nBadBLocal = 0, nBadRef = 0, nBadTruthB = 0, nBadLocation = 0,
       nBadLocationPattern = 0;
  std::map<std::string, long> mismatches;  // field -> count
  auto mismatch = [&](const std::string& field, long n = 1) { mismatches[field] += n; };

  while (EVENT::LCEvent* evt = reader->readNextEvent()) {
    if (nMax >= 0 && seq >= nMax) break;
    for (const std::string& name : *evt->getCollectionNames()) {
      EVENT::LCCollection* col = evt->getCollection(name);
      if (col->getTypeName() != EVENT::LCIO::TRACK) continue;
      const bool truth = name.find("Truth") != std::string::npos;
      for (int it = 0; it < col->getNumberOfElements(); ++it) {
        auto* trk = static_cast<EVENT::Track*>(col->getElementAt(it));
        const auto& tss = trk->getTrackStates();
        ++nTracks;
        std::map<int, int> locCount;     // lcsim location code -> number of states
        std::map<int, float> locRefX;    // lcsim location code -> x_trk of the reference point
        if (haveRef) {
          auto rt = refTracks.find({seq, name, it});
          if (rt == refTracks.end()) {
            ++nMissingInRef;
          } else {
            if (rt->second.nStates != static_cast<int>(tss.size())) mismatch("nStates");
            if (rt->second.chi2 != trk->getChi2()) mismatch("chi2");
            if (rt->second.ndf != trk->getNdf()) mismatch("ndf");
            refTracks.erase(rt);
          }
        }
        for (int is = 0; is < static_cast<int>(tss.size()); ++is) {
          const EVENT::TrackState* ts = tss[is];
          ++nStates;
          ++locCount[ts->getLocation()];
          locRefX[ts->getLocation()] = ts->getReferencePoint()[0];
          if (!hpsacts::trackStateLocationFromLcio(ts->getLocation())) ++nBadLocation;
          if (is == 0 && !truth && ts->getLocation() != toLcio(Loc::AtPerigee)) ++nBadLocation;
          const auto* impl = dynamic_cast<const IMPL::TrackStateImpl*>(ts);
          if (!impl) { ++nBadImpl; continue; }
          const float bLocal = impl->getBLocal();
          const auto& cov = ts->getCovMatrix();
          const float* refPt = ts->getReferencePoint();

          // 1. intrinsic checks
          if (noBLocal) {
            if (bLocal != 0.f) ++nBadBLocal;
          } else if (truth) {
            if (!(bLocal > 0.f)) ++nBadTruthB;
          }
          if (!truth) {
            // diagonal of the packed lower triangle: indices 0, 2, 5, 9, 14
            for (int d : {0, 2, 5, 9, 14}) {
              if (!(cov[d] > 0.f)) { ++nBadDiag; break; }
            }
            if (!noBLocal && !(bLocal > 0.f && bLocal <= 1.f)) ++nBadBLocal;
            if (ts->getLocation() == toLcio(Loc::AtOther) && !(refPt[0] > 20.f && refPt[0] < 1000.f)) ++nBadRef;
          }

          // 2. bit-identical to lcsim
          if (!haveRef) continue;
          auto rs = refStates.find({seq, name, it, is});
          if (rs == refStates.end()) { ++nMissingInRef; continue; }
          const RefState& r = rs->second;
          const std::array<float, 6> par{ts->getD0(), ts->getPhi(), ts->getOmega(), ts->getZ0(), ts->getTanLambda(),
                                         bLocal};
          static const std::array<const char*, 6> parName{"d0", "phi", "omega", "z0", "tanLambda", "bLocal"};
          if (r.location != ts->getLocation()) mismatch("location");
          for (int k = 0; k < (noBLocal ? 5 : 6); ++k) {
            if (r.par[k] != par[k]) mismatch(parName[k]);
          }
          for (int k = 0; k < 15; ++k) {
            if (r.cov[k] != cov[k]) mismatch("cov[" + std::to_string(k) + "]");
          }
          for (int k = 0; k < 3; ++k) {
            if (r.ref[k] != refPt[k]) mismatch("ref[" + std::to_string(k) + "]");
          }
          ++nMatched;
          refStates.erase(rs);
        }
        if (!truth) {
          auto n = [&](Loc l) { return locCount.contains(toLcio(l)) ? locCount.at(toLcio(l)) : 0; };
          auto x = [&](Loc l) { return locRefX.at(toLcio(l)); };
          const bool counts = n(Loc::AtPerigee) == 1 && n(Loc::AtTarget) == 1 && n(Loc::AtFirstHit) == 1 &&
                              n(Loc::AtLastHit) == 1 && n(Loc::AtCalorimeter) == 1 && n(Loc::AtOther) >= 1;
          if (!counts || x(Loc::AtTarget) != x(Loc::AtPerigee) || !(x(Loc::AtFirstHit) < x(Loc::AtLastHit)) ||
              !(x(Loc::AtLastHit) < x(Loc::AtCalorimeter)))
            ++nBadLocationPattern;
        }
      }
    }
    ++seq;
  }
  reader->close();

  std::cout << "C++ LCIO: " << seq << " events, " << nTracks << " tracks, " << nStates << " track states" << std::endl;
  BOOST_TEST(nStates > 0);
  BOOST_TEST(nBadImpl == 0, nBadImpl << " TrackStates are not IMPL::TrackStateImpl");
  BOOST_TEST(nBadDiag == 0, nBadDiag << " KalmanFullTracks states with a non-positive covariance diagonal");
  BOOST_TEST(nBadBLocal == 0, nBadBLocal << (noBLocal ? " states with bLocal != 0 in a converted file"
                                                      : " KalmanFullTracks states with bLocal outside (0, 1] T"));
  BOOST_TEST(nBadRef == 0, nBadRef << " per-layer states with a reference point outside the SVT (x_trk)");
  BOOST_TEST(nBadTruthB == 0, nBadTruthB << " truth track states with bLocal <= 0");
  BOOST_TEST(nBadLocation == 0, nBadLocation << " states with an unknown location code, or not AtPerigee first");
  BOOST_TEST(nBadLocationPattern == 0,
             nBadLocationPattern << " KalmanFullTracks tracks whose locations do not follow the lcsim pattern");

  if (haveRef) {
    std::cout << "compared with lcsim: " << nMatched << " track states" << std::endl;
    for (const auto& [field, n] : mismatches) std::cout << "  mismatch " << field << ": " << n << std::endl;
    BOOST_TEST(mismatches.empty(), mismatches.size() << " fields differ from lcsim");
    BOOST_TEST(nMissingInRef == 0, nMissingInRef << " tracks/states read by C++ but not by lcsim");
    // when the whole file is read, lcsim must not have seen anything the C++ reader missed
    if (nMax < 0) {
      BOOST_TEST(refTracks.empty(), refTracks.size() << " lcsim tracks not seen by the C++ reader");
      BOOST_TEST(refStates.empty(), refStates.size() << " lcsim track states not seen by the C++ reader");
    }
  }
}
