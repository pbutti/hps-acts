#pragma once
// Helpers of test_java_propagation: hps-java smoothed Kalman track states (KalmanFullTracks) vs ACTS propagation.
// Plan: HPS_ACTS_SEQUENCER_PLAN.md, "Propagation tests against Java's smoothed states". The conventions below were
// established on muon_filt_readout_recon.slcio (4430 tracks, HPS_Run2021Pass1_v10-dev_14272) with the prototype
// study of 2026-12-09; the numbers quoted are from that study.
//
// What hps-java does, and how it is reproduced here (hps-java/tracking/src/main/java/org/hps/recon/tracking/...):
//  * Field: KalmanInterface.getFielD clamps the HPS position to |y_det| <= 70 mm and -225 <= x_det <= 270 mm before
//    the map lookup; lcsim FieldMap3D returns 0 outside its grid. JavaClampedField does the same. (ACTS's
//    InterpolatedBFieldMap returns an error outside the grid, which stops propagations to the ECAL that leave
//    |z_trk| = 70 mm; with zero outside instead of the clamp, AtCalorimeter d0 differs by up to 19 mm, pull 6.)
//  * Material: silicon only, x/X0 = t / X0_Java / |cos| with X0_Java = 218.2 / 2.329 mm = 93.688 mm
//    (KalmanPatRecHPS, MeasurementSite), t = MaterialSupervisor thickness (JSON "thickness"). Highland formula
//    without beta (HelixState.projMSangle), noise on phi0 and tanLambda only (HelixState.getQ). No energy loss.
//    ACTS: the hps-acts geometry (silicon slab, X0 93.661 mm: x/X0 is 2.9e-4 higher), MaterialInteractor with
//    energy loss off, and a zero-mass muon hypothesis so that ACTS's Highland (non-electron) has beta = 1.
//  * A Java site state (AtOther/AtFirstHit/AtLastHit) is the state BEFORE the scattering in its own sensor, going
//    outward: the KF prediction adds the previous site's silicon (MeasurementSite.predict, StateVector.predict).
//    This is ACTS's default for surface material (splitFactor 1): leaving the start surface forward applies its
//    material, backward does not; arriving at the target forward does not, backward does. (The opposite convention
//    fails: z0 variance ratio 0.54 instead of 1.00 at the outer hole states.)
//  * AtTarget / AtPerigee: RK from the innermost site, no noise toward the target; AtCalorimeter: RK from the
//    outermost site plus the noise of the hps-java "yScat" layers, which are the plane-centre x of the FIRST
//    BOTTOM module of each layer, frozen at the first event (KalmanPatRecHPS.kalmanPatRec), with a 2 mm tolerance
//    (HelixState.helixStepper). For top tracks the bottom layers are 17 mm downstream, so the top AtCalorimeter
//    covariance gets the noise of layers 13 and 14 (layer 13 is counted twice).
//  * The RK covariance (helixStepper) is a chain of helices in 20 mm steps, each in the field at the start of the
//    step (first-order in the field gradient): phi0 variance at the beam spot 0.7% larger than ACTS's RK
//    (emulateJavaStepper reproduces Java to 2e-3). The covariance refers to the pivot = plane origin (beam spot,
//    ECAL plane centre (1448, 0, 0)), the parameters to the intercept.
//  * The KF between two sites is a single helix in the field of the inner site: hole-state means differ from an
//    exact RK transport by up to 0.6 sigma (140 um); emulateJavaKF reproduces them to 1e-3 sigma.
//  * Java keeps a site (and its noise) in every layer, also where the track is outside the sensor or crosses the
//    other module of the layer ("sensor miss"); ACTS adds material only where the track crosses silicon. Of the
//    tracks with outer holes, 334 of 2011 (not mis-reconstructed) cross exactly the sensors of their Java hole
//    sites; the others are compared on the parameters only.
#include "TestUtils.h"

#include "hpsacts/HpsField.h"
#include "hpsacts/HpsGeometry.h"
#include "hpsacts/HpsTrackParams.h"
#include "hpsacts/HpsTrackStateLocation.h"

#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>
#include <Acts/MagneticField/ConstantBField.hpp>
#include <Acts/MagneticField/MagneticFieldProvider.hpp>
#include <Acts/Propagator/ActorList.hpp>
#include <Acts/Propagator/DefaultActor.hpp>
#include <Acts/Propagator/EigenStepper.hpp>
#include <Acts/Propagator/MaterialInteractor.hpp>
#include <Acts/Propagator/Navigator.hpp>
#include <Acts/Propagator/Propagator.hpp>
#include <Acts/Propagator/VoidNavigator.hpp>
#include <Acts/Surfaces/CurvilinearSurface.hpp>
#include <Acts/Surfaces/PerigeeSurface.hpp>
#include <Acts/Surfaces/PlaneSurface.hpp>

#include <EVENT/LCCollection.h>
#include <EVENT/LCEvent.h>
#include <EVENT/LCRelation.h>
#include <EVENT/MCParticle.h>
#include <EVENT/Track.h>
#include <EVENT/TrackState.h>
#include <IMPL/TrackStateImpl.h>
#include <IO/LCReader.h>
#include <IOIMPL/LCFactory.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace hpsacts::test::jprop {

namespace u = Acts::UnitConstants;
using V3 = Acts::Vector3;
using Loc = hpsacts::TrackStateLocation;

/// hps-java's silicon radiation length: (21.82 / rho) * 10 mm with rho = 2.329 (KalmanPatRecHPS, MeasurementSite).
inline constexpr double kJavaX0 = 218.2 / 2.329;
/// HelixState.helixStepper: step and tolerance (mm).
inline constexpr double kJavaStep = 20., kJavaTol = 2.;

// ------------------------------------------------------------------------------------------------ Java states
struct JState {
  int loc = -1;
  Acts::Vector<5> par = Acts::Vector<5>::Zero();  // d0 phi0 omega z0 tanLambda
  std::array<double, 15> cov{};
  V3 ref = V3::Zero();
  double bLocal = 0;  // T
  // filled by locate() for site states
  int sensor = -1;
  bool inBounds = false;
  double planeDist = 1e9;
};

struct JTrack {
  long event = 0;  // sequential event index in the slcio
  int eventNumber = 0;
  int index = 0;   // index in KalmanFullTracks
  std::string category;  // fixture category (informational)
  double chi2 = 0;
  int ndf = 0;
  int nHits = 0;
  bool hasMc = false;
  double qMc = 0;
  V3 pMc = V3::Zero(), vMc = V3::Zero();  // tracking frame, GeV and mm
  JState perigee, target, cal;
  std::vector<JState> sites;  // AtOther / AtFirstHit / AtLastHit, sorted by x_trk
  int iFirst = -1, iLast = -1;

  const JState& sIn() const { return sites.front(); }
  const JState& sOut() const { return sites.back(); }
  const JState& sFirst() const { return sites.at(iFirst); }
  const JState& sLast() const { return sites.at(iLast); }
  int nInner() const { return iFirst; }
  int nOuter() const { return static_cast<int>(sites.size()) - 1 - iLast; }
  bool top() const { return sites.front().ref.z() > 0; }
  std::string name() const {
    return "event " + std::to_string(event) + " track " + std::to_string(index) +
           (category.empty() ? "" : " [" + category + "]");
  }

  /// Finish after the states are filled: sort the sites, find FirstHit/LastHit. False if incomplete.
  bool finish() {
    std::sort(sites.begin(), sites.end(), [](const JState& a, const JState& b) { return a.ref.x() < b.ref.x(); });
    for (size_t k = 0; k < sites.size(); ++k) {
      if (sites[k].loc == toLcio(Loc::AtFirstHit)) iFirst = static_cast<int>(k);
      if (sites[k].loc == toLcio(Loc::AtLastHit)) iLast = static_cast<int>(k);
    }
    return iFirst >= 0 && iLast >= 0 && perigee.loc >= 0 && target.loc >= 0 && cal.loc >= 0;
  }
  void add(const JState& s) {
    switch (static_cast<Loc>(s.loc)) {
      case Loc::AtPerigee: perigee = s; break;
      case Loc::AtTarget: target = s; break;
      case Loc::AtCalorimeter: cal = s; break;
      default: sites.push_back(s);
    }
  }
};

/// p from AtPerigee (bLocal of the file, hps-java's own momentum)
inline double javaMomentum(const JTrack& t) {
  const double pt = 0.299792458e-3 * t.perigee.bLocal / std::abs(t.perigee.par[2]);
  return pt * std::sqrt(1 + t.perigee.par[4] * t.perigee.par[4]);
}

/// Mis-reconstructed vs MC: wrong charge (q = -sign(omega), the HPS rule) or p_T off by more than 30%.
inline bool misreconstructed(const JTrack& t) {
  if (!t.hasMc) return false;
  const double q = t.perigee.par[2] > 0 ? -1. : 1.;
  const double pt = 0.299792458e-3 * t.perigee.bLocal / std::abs(t.perigee.par[2]);
  return q != t.qMc || std::abs(pt / t.pMc.head<2>().norm() - 1) > 0.3;
}

inline JState stateFromLcio(const EVENT::TrackState* ts) {
  JState j;
  j.loc = ts->getLocation();
  j.par << ts->getD0(), ts->getPhi(), ts->getOmega(), ts->getZ0(), ts->getTanLambda();
  const auto& c = ts->getCovMatrix();
  for (int k = 0; k < 15; ++k) j.cov[k] = c[k];
  const float* r = ts->getReferencePoint();
  j.ref = V3(r[0], r[1], r[2]);
  const auto* impl = dynamic_cast<const IMPL::TrackStateImpl*>(ts);
  j.bLocal = impl ? impl->getBLocal() : 0;
  return j;
}

/// KalmanFullTracks (+ MC relation) of an hps-java slcio. maxEvents < 0: whole file.
inline std::vector<JTrack> readSlcio(const std::string& path, long maxEvents = -1) {
  std::vector<JTrack> out;
  std::unique_ptr<IO::LCReader> rd(IOIMPL::LCFactory::getInstance()->createLCReader());
  rd->open(path);
  long nev = 0;
  while (auto* ev = rd->readNextEvent()) {
    if (maxEvents >= 0 && nev >= maxEvents) break;
    ++nev;
    auto col = [&](const char* n) -> EVENT::LCCollection* {
      try { return ev->getCollection(n); } catch (...) { return nullptr; }
    };
    auto* trks = col("KalmanFullTracks");
    if (!trks) continue;
    std::map<EVENT::LCObject*, EVENT::MCParticle*> trk2mc;
    if (auto* rel = col("KalmanFullTracksToMCParticleRelations"))
      for (int i = 0; i < rel->getNumberOfElements(); ++i) {
        auto* r = static_cast<EVENT::LCRelation*>(rel->getElementAt(i));
        trk2mc[r->getFrom()] = dynamic_cast<EVENT::MCParticle*>(r->getTo());
      }
    for (int it = 0; it < trks->getNumberOfElements(); ++it) {
      auto* t = static_cast<EVENT::Track*>(trks->getElementAt(it));
      JTrack jt;
      jt.event = nev - 1;
      jt.eventNumber = ev->getEventNumber();
      jt.index = it;
      jt.chi2 = t->getChi2();
      jt.ndf = t->getNdf();
      jt.nHits = static_cast<int>(t->getTrackerHits().size());
      for (auto* ts : t->getTrackStates()) jt.add(stateFromLcio(ts));
      if (auto m = trk2mc.find(t); m != trk2mc.end() && m->second) {
        const double* p = m->second->getMomentum();
        const double* v = m->second->getVertex();
        jt.hasMc = true;
        jt.qMc = m->second->getCharge();
        jt.pMc = V3(p[2], p[0], p[1]);  // detector -> tracking frame
        jt.vMc = V3(v[2], v[0], v[1]);
      }
      if (jt.finish()) out.push_back(std::move(jt));
    }
  }
  rd->close();
  return out;
}

/// The text fixture written by tools/java_propagation_fixture.cxx (format in that file).
inline std::vector<JTrack> readFixture(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::vector<JTrack> out;
  std::string line;
  JTrack cur;
  bool open = false;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line);
    std::string tag;
    is >> tag;
    if (tag == "T") {
      cur = JTrack{};
      int hasMc = 0;
      is >> cur.event >> cur.eventNumber >> cur.index >> cur.category >> cur.chi2 >> cur.ndf >> cur.nHits >> hasMc >>
          cur.qMc >> cur.pMc.x() >> cur.pMc.y() >> cur.pMc.z() >> cur.vMc.x() >> cur.vMc.y() >> cur.vMc.z();
      cur.hasMc = hasMc != 0;
      open = true;
    } else if (tag == "S" && open) {
      JState s;
      is >> s.loc;
      for (int k = 0; k < 5; ++k) is >> s.par[k];
      is >> s.bLocal >> s.ref.x() >> s.ref.y() >> s.ref.z();
      for (int k = 0; k < 15; ++k) is >> s.cov[k];
      if (!is) throw std::runtime_error("bad state line in " + path + ": " + line);
      cur.add(s);
    } else if (tag == "E" && open) {
      if (!cur.finish()) throw std::runtime_error("incomplete track in " + path + ": " + cur.name());
      out.push_back(std::move(cur));
      open = false;
    } else {
      throw std::runtime_error("unexpected line in " + path + ": " + line);
    }
  }
  return out;
}

// ------------------------------------------------------------------------------------------------ field
/// The field as hps-java sees it (see the header comment): clamp |z_trk| <= 70, -225 <= y_trk <= 270, zero outside.
class JavaClampedField final : public Acts::MagneticFieldProvider {
 public:
  explicit JavaClampedField(std::shared_ptr<const hpsacts::HpsFieldMap> m) : m_map(std::move(m)) {}
  Cache makeCache(const Acts::MagneticFieldContext& mctx) const override { return m_map->makeCache(mctx); }
  Acts::Result<Acts::Vector3> getField(const Acts::Vector3& p, Cache& c) const override {
    Acts::Vector3 q = p;
    q.y() = std::clamp(q.y(), -225., 270.);
    q.z() = std::clamp(q.z(), -70. + 1e-6, 70. - 1e-6);  // +-70 is the grid edge: stay inside ACTS's grid
    if (!m_map->isInside(q)) return Acts::Result<Acts::Vector3>::success(Acts::Vector3::Zero());
    return m_map->getField(q, c);
  }

 private:
  std::shared_ptr<const hpsacts::HpsFieldMap> m_map;
};

// ------------------------------------------------------------------------------------------------ setup
/// What may be broken on purpose (mutation checks, plan class 4).
struct Settings {
  hpsacts::ChargeConvention charge = hpsacts::ChargeConvention::FieldSign;
  std::optional<double> bLocalOverride;  // T, instead of each state's own bLocal
  bool material = true;                  // multiple scattering in the navigator propagations
};

struct YScat {
  double x, xl;
};

struct Env {
  Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  Acts::MagneticFieldContext mctx;
  std::shared_ptr<const Acts::MagneticFieldProvider> field;
  hpsacts::HpsTrackingGeometry geo;
  /// zero-mass muon: ACTS's Highland formula (non-electron) with beta = 1, as hps-java
  Acts::ParticleHypothesis hypo = Acts::ParticleHypothesis::muon().withAlteredMass(0.f);
  std::map<std::int64_t, double> javaThickness;  // sensor_id -> JSON "thickness" (MaterialSupervisor)
  std::vector<YScat> javaYScat;                  // KalmanPatRecHPS.yScat / XLscat
  Settings set;

  Env(const std::string& geometryJson, const std::string& fieldMap) {
    hpsacts::FieldMapConfig fc;
    fc.file = fieldMap;
    field = std::make_shared<JavaClampedField>(hpsacts::loadFieldMap(fc));
    geo = hpsacts::buildTrackingGeometry(hpsacts::readSvtJson(geometryJson), gctx, hpsacts::BuildOptions{});
    std::ifstream in(geometryJson);
    const auto j = nlohmann::json::parse(in);
    for (const auto& sj : j.at("sensors"))
      javaThickness[sj.at("sensor_id").get<std::int64_t>()] = sj.at("thickness").get<double>();
    // hps-java's yScat: the first bottom module of each layer in its module order. For L9-14 (two bottom modules)
    // the hole module: established from the AtCalorimeter covariances (the slot choice fails for bottom-hole tracks).
    for (int lyr = 1; lyr <= 14; ++lyr) {
      for (const auto& e : geo.elements) {
        const auto& sp = e->spec();
        if (sp.top || sp.layer != lyr) continue;
        if (lyr >= 9 && sp.name.find("slot") != std::string::npos) continue;
        javaYScat.push_back({sp.translation.x(), javaThickness.at(sp.sensorId) / kJavaX0});
        break;
      }
    }
  }

  const hpsacts::HpsSensorElement& element(const JState& s) const { return *geo.elements.at(s.sensor); }
  double bOf(const JState& s) const { return set.bLocalOverride.value_or(s.bLocal); }
};

/// The ACTS sensor whose plane contains the Java reference point, and whether the point is inside the silicon.
/// Several sensors can share a plane (the hole and slot modules of layers 4-7 are coplanar): among the sensors
/// within 10 um of the point, the one that contains it; otherwise the nearest plane.
inline void locate(const Env& env, JState& j) {
  constexpr double kOnPlane = 0.01;  // mm
  int best = -1;
  double bestDist = 1e9;
  bool bestIn = false;
  for (size_t i = 0; i < env.geo.elements.size(); ++i) {
    const auto& e = *env.geo.elements[i];
    const V3 l = e.localToGlobalTransform(env.gctx).inverse() * j.ref;
    const auto& sp = e.spec();
    const bool in = std::abs(l.x() - sp.center.x()) <= sp.halfLengths.x() &&
                    std::abs(l.y() - sp.center.y()) <= sp.halfLengths.y();
    const double d = std::abs(l.z());
    const bool better = best < 0 || (d < kOnPlane && in && !(bestDist < kOnPlane && bestIn)) ||
                        (!(bestDist < kOnPlane && bestIn) == !(d < kOnPlane && in) && d < bestDist);
    if (better) {
      best = static_cast<int>(i);
      bestDist = d;
      bestIn = in;
    }
  }
  j.sensor = best;
  j.planeDist = bestDist;
  j.inBounds = bestIn;
}
inline void locate(const Env& env, JTrack& t) {
  for (auto& s : t.sites) locate(env, s);
}

// ------------------------------------------------------------------------------------------------ conversion
inline Acts::BoundTrackParameters toActs(const Env& env, const JState& j) {
  hpsacts::LcioHelix h = hpsacts::helixFromVector(j.par);
  h.cov = j.cov;
  hpsacts::LcioToActsConfig cfg;
  cfg.charge = env.set.charge;
  cfg.particleHypothesis = env.hypo;
  return hpsacts::lcioToActs(h, j.ref, -env.bOf(j) * u::T, cfg);
}

/// ACTS (on a perigee) vs Java state, in LCIO parameters with the Java state's bLocal.
struct Cmp {
  Acts::Vector<5> d = Acts::Vector<5>::Zero();      // ACTS - Java
  Acts::Vector<5> pull = Acts::Vector<5>::Zero();   // d / sigma_Java
  Acts::Vector<5> ratio = Acts::Vector<5>::Ones();  // covariance diagonal ACTS / Java
  double maxAbsPull() const { return pull.cwiseAbs().maxCoeff(); }
  std::string str() const {
    std::ostringstream o;
    o << "pulls (d0 phi0 omega z0 tanL) " << pull.transpose() << "; dd0 " << d[0] * 1e3 << " um, dz0 " << d[3] * 1e3
      << " um; cov ratios " << ratio.transpose();
    return o.str();
  }
};

inline Cmp compare(const Env& env, const Acts::BoundTrackParameters& a, const JState& j) {
  const hpsacts::LcioHelix h = hpsacts::actsToLcio(a, -env.bOf(j) * u::T, env.gctx, env.set.charge);
  const Acts::Vector<5> av = hpsacts::helixVector(h);
  const auto ca = hpsacts::unpackCov15(h.cov), cj = hpsacts::unpackCov15(j.cov);
  Cmp c;
  for (int i = 0; i < 5; ++i) {
    c.d[i] = av[i] - j.par[i];
    if (i == 1) c.d[i] = std::remainder(c.d[i], 2 * std::numbers::pi);
    c.pull[i] = c.d[i] / std::sqrt(cj(i, i));
    c.ratio[i] = ca(i, i) / cj(i, i);
  }
  return c;
}

// ------------------------------------------------------------------------------------------------ propagation
using VoidProp = Acts::Propagator<Acts::EigenStepper<>, Acts::VoidNavigator>;
using NavProp = Acts::Propagator<Acts::EigenStepper<>, Acts::Navigator>;
using NavActors = Acts::ActorList<Acts::DefaultActor, Acts::MaterialInteractor>;

inline std::shared_ptr<Acts::PerigeeSurface> perigee(const V3& r) {
  return Acts::Surface::makeShared<Acts::PerigeeSurface>(r);
}

/// Direction from the parameters toward a point (sign of the projection on the momentum direction).
inline Acts::Direction dirTo(const Env& env, const Acts::BoundTrackParameters& p, const V3& to) {
  return (to - p.position(env.gctx)).dot(p.direction()) >= 0 ? Acts::Direction::Forward()
                                                              : Acts::Direction::Backward();
}

/// EigenStepper in `field` (default: the Java-clamped map), no navigator, no material.
inline Acts::Result<Acts::BoundTrackParameters> voidProp(
    const Env& env, const Acts::BoundTrackParameters& start, const Acts::Surface& target, Acts::Direction dir,
    std::shared_ptr<const Acts::MagneticFieldProvider> field = nullptr) {
  VoidProp prop{Acts::EigenStepper<>(field ? field : env.field), Acts::VoidNavigator{}};
  VoidProp::Options<> o(env.gctx, env.mctx);
  o.direction = dir;
  o.maxSteps = 10000;
  o.pathLimit = 5 * u::m;
  auto r = prop.propagate(start, target, o);
  if (!r.ok()) return r.error();
  return std::move(*r->endParameters);
}

struct NavResult {
  std::optional<Acts::BoundTrackParameters> end;
  std::vector<int> materialSensors;  // element indices where material was applied (x/X0 > 0), in order
  double x0 = 0;
  std::string error;
};

/// Navigator on the hps-acts tracking geometry + MaterialInteractor (MS per Settings, energy loss off).
inline NavResult navProp(const Env& env, const Acts::BoundTrackParameters& start, const Acts::Surface& target,
                         Acts::Direction dir) {
  NavResult res;
  Acts::Navigator::Config ncfg{env.geo.trackingGeometry};
  ncfg.resolveSensitive = true;
  ncfg.resolveMaterial = true;
  ncfg.resolvePassive = false;
  NavProp prop(Acts::EigenStepper<>(env.field), Acts::Navigator(ncfg));
  NavProp::Options<NavActors> o(env.gctx, env.mctx);
  o.direction = dir;
  o.maxSteps = 10000;
  o.pathLimit = 5 * u::m;
  o.stopAtEndOfWorld = false;            // the ECAL plane is outside the tracking geometry
  o.stepping.maxStepSize = 20 * u::mm;   // no trial steps far outside the field map
  auto& mi = o.actor.get<Acts::MaterialInteractor>();
  mi.energyLoss = false;  // hps-java has none
  mi.multipleScattering = env.set.material;
  mi.recordInteractions = true;
  auto state = prop.makeState(o);
  auto r = prop.propagate(state, start, &target);
  if (!r.ok()) {
    res.error = r.error().message();
    return res;
  }
  res.end = std::move(*r->endParameters);
  const auto& rm = state.actor.get<Acts::MaterialInteractor::State>();
  res.x0 = rm.materialInX0;
  for (const auto& m : rm.materialInteractions) {
    if (m.materialSlab.thicknessInX0() <= 0 || m.surface == nullptr) continue;
    auto it = env.geo.byGeometryId.find(m.surface->geometryId().value());
    res.materialSensors.push_back(it == env.geo.byGeometryId.end() ? -1 : static_cast<int>(it->second));
  }
  return res;
}

/// A Java site state as bound parameters on its ACTS sensor surface (zero-length transport from the perigee).
/// Through an unbounded copy of the plane, then bound to the geometry surface itself (same transform, so the same
/// local parameters): a smoothed hit-site state can lie just outside its sensor (5 of 4430 AtLastHit states), and
/// the navigator must start on the geometry surface for the start-surface material to be applied.
inline Acts::Result<Acts::BoundTrackParameters> onSensor(const Env& env, const JState& j) {
  const auto start = toActs(env, j);
  const auto& e = env.element(j);
  auto plane = Acts::Surface::makeShared<Acts::PlaneSurface>(e.localToGlobalTransform(env.gctx));
  auto r = voidProp(env, start, *plane, Acts::Direction::Forward());
  if (!r.ok()) r = voidProp(env, start, *plane, Acts::Direction::Backward());
  if (!r.ok()) return r;
  return Acts::BoundTrackParameters(e.surface().getSharedPtr(), r->parameters(), r->covariance(),
                                    r->particleHypothesis());
}

/// Target for a Java site: its ACTS sensor surface if the Java point is inside the silicon (the navigator needs
/// the bounds), else an unbounded plane at the same place (no material there anyway).
inline std::shared_ptr<const Acts::Surface> siteTarget(const Env& env, const JState& j) {
  const auto& e = env.element(j);
  if (j.inBounds) return e.surface().getSharedPtr();
  return Acts::Surface::makeShared<Acts::PlaneSurface>(e.localToGlobalTransform(env.gctx));
}

/// From a surface at a Java site back onto the perigee at the Java pivot (distance ~0).
inline Acts::Result<Acts::BoundTrackParameters> toJavaPerigee(const Env& env, const Acts::BoundTrackParameters& p,
                                                              const JState& j) {
  auto pg = perigee(j.ref);
  auto r = voidProp(env, p, *pg, Acts::Direction::Forward());
  if (!r.ok()) r = voidProp(env, p, *pg, Acts::Direction::Backward());
  return r;
}

// ------------------------------------------------------------------------------------------------ Java emulation
inline double javaTheta0(double p, double xl) {  // HelixState.projMSangle
  if (xl <= 0) return 0;
  return (0.0136 / std::abs(p)) * std::sqrt(xl) * (1.0 + 0.038 * std::log(xl));
}

/// Java's MS noise (Q on phi0 and tanLambda) as ACTS bound-angle variances; x = xl0 / |cos|.
inline Acts::BoundTrackParameters addJavaNoise(const Acts::BoundTrackParameters& b, double xlOverCos) {
  const double th0 = javaTheta0(std::abs(1. / b.qOverP()), xlOverCos);
  Acts::BoundMatrix c = *b.covariance();
  const double sinT = std::sin(b.parameters()[Acts::eBoundTheta]);
  c(Acts::eBoundPhi, Acts::eBoundPhi) += th0 * th0 / (sinT * sinT);
  c(Acts::eBoundTheta, Acts::eBoundTheta) += th0 * th0;
  return Acts::BoundTrackParameters(b.referenceSurface().getSharedPtr(), b.parameters(), c, b.particleHypothesis());
}

/// The yScat layers hps-java's helixStepper scatters at between the start plane centre x0 and the target plane
/// origin x1 (step points with their XL). The start layer only going downstream.
struct StepperPlan {
  double startXl = 0;          // start layer XL (0 = none)
  std::vector<YScat> points;   // step planes in order, xl > 0 where Java adds noise
};
inline StepperPlan javaStepperPlan(const Env& env, double x0, double x1) {
  StepperPlan plan;
  int nSteps = static_cast<int>(std::abs(x1 - x0) / kJavaStep);
  if (nSteps < 1) nSteps = 1;
  const double yStep = (x1 - x0) / nSteps, dir = yStep > 0 ? 1 : -1;
  if (x1 > x0)
    for (const auto& y : env.javaYScat)
      if (std::abs(x0 - y.x) < kJavaTol) plan.startXl = y.xl;
  double yNext = x0;
  for (int i = 0; i < nSteps; ++i) {
    const double yLast = yNext;
    yNext += yStep;
    double xlNext = 0;
    for (const auto& y : env.javaYScat) {
      if (dir * y.x > dir * yLast + kJavaTol && dir * y.x < dir * yNext - kJavaTol) plan.points.push_back(y);
      else if (y.x >= yNext - kJavaTol && y.x <= yNext + kJavaTol) xlNext = y.xl;
    }
    plan.points.push_back({yNext, xlNext});
  }
  std::sort(plan.points.begin(), plan.points.end(), [dir](auto& a, auto& b) { return dir * a.x < dir * b.x; });
  return plan;
}
inline int nJavaNoiseLayers(const StepperPlan& p) {
  int n = p.startXl > 0;
  for (auto& q : p.points) n += q.xl > 0;
  return n;
}

/// ACTS emulation of hps-java's RK covariance (HelixState.helixStepper): helices in the constant field at the
/// start of each step, Java's noise at the yScat layers, final pivot `targetRef` (Java: the plane origin).
/// Only the covariance is meaningful (Java takes the parameters from its RK).
inline Acts::Result<Acts::BoundTrackParameters> emulateJavaStepper(const Env& env, const JState& start, double x0,
                                                                   double x1, const V3& targetRef) {
  const StepperPlan plan = javaStepperPlan(env, x0, x1);
  Acts::BoundTrackParameters cur = toActs(env, start);
  if (plan.startXl > 0) cur = addJavaNoise(cur, plan.startXl / std::abs(cur.direction().x()));
  auto cache = env.field->makeCache(env.mctx);
  for (size_t k = 0; k < plan.points.size(); ++k) {
    const bool last = k + 1 == plan.points.size();
    auto cf = std::make_shared<Acts::ConstantBField>(*env.field->getField(cur.position(env.gctx), cache));
    const V3 here = cur.position(env.gctx);
    std::shared_ptr<const Acts::Surface> tgt;
    Acts::Direction dir = Acts::Direction::Forward();
    if (last) {
      tgt = perigee(targetRef);
      dir = dirTo(env, cur, targetRef);
    } else {
      tgt = Acts::CurvilinearSurface(V3(plan.points[k].x, 0, 0), V3::UnitX()).planeSurface();
      dir = dirTo(env, cur, V3(plan.points[k].x, here.y(), here.z()));
    }
    auto r = voidProp(env, cur, *tgt, dir, cf);
    if (!r.ok()) return r.error();
    cur = *r;
    if (!last && plan.points[k].xl > 0) cur = addJavaNoise(cur, plan.points[k].xl / std::abs(cur.direction().x()));
  }
  return cur;
}

/// ACTS RK (full field) with hps-java's yScat noise as helixStepper adds it between x0 (start plane centre) and x1
/// (target plane origin); final pivot `targetRef`. Isolates the noise model from Java's field integration.
inline Acts::Result<Acts::BoundTrackParameters> emulateJavaRk(const Env& env, const JState& start, double x0,
                                                              double x1, const V3& targetRef) {
  const StepperPlan plan = javaStepperPlan(env, x0, x1);
  Acts::BoundTrackParameters cur = toActs(env, start);
  if (plan.startXl > 0) cur = addJavaNoise(cur, plan.startXl / std::abs(cur.direction().x()));
  for (size_t k = 0; k + 1 < plan.points.size(); ++k) {
    if (plan.points[k].xl <= 0) continue;
    const V3 here = cur.position(env.gctx);
    auto pl = Acts::CurvilinearSurface(V3(plan.points[k].x, 0, 0), V3::UnitX()).planeSurface();
    auto r = voidProp(env, cur, *pl, dirTo(env, cur, V3(plan.points[k].x, here.y(), here.z())));
    if (!r.ok()) return r.error();
    cur = addJavaNoise(*r, plan.points[k].xl / std::abs(r->direction().x()));
  }
  return voidProp(env, cur, *perigee(targetRef), dirTo(env, cur, targetRef));
}

/// ACTS emulation of hps-java's KF/smoother between sites without a measurement (site index `from` to `to`): one
/// helix per site interval in the constant field at the inner site, Java's noise at each Java site (forward: the
/// start site, before the transport; inward: the destination site), on the Java site planes.
inline Acts::Result<Acts::BoundTrackParameters> emulateJavaKF(const Env& env, const JTrack& t, int from, int to) {
  const int step = to > from ? 1 : -1;
  Acts::BoundTrackParameters cur = toActs(env, t.sites.at(from));
  auto cache = env.field->makeCache(env.mctx);
  auto noise = [&](int k) {
    const auto& e = env.element(t.sites[k]);
    const V3 n = e.localToGlobalTransform(env.gctx).rotation().col(2);
    cur = addJavaNoise(cur, env.javaThickness.at(e.spec().sensorId) / kJavaX0 / std::abs(n.dot(cur.direction())));
  };
  for (int k = from; k != to; k += step) {
    const int nxt = k + step;
    if (step > 0) noise(k);
    const V3 bpos = step > 0 ? t.sites[k].ref : t.sites[nxt].ref;
    auto cf = std::make_shared<Acts::ConstantBField>(*env.field->getField(bpos, cache));
    auto pl = Acts::Surface::makeShared<Acts::PlaneSurface>(env.element(t.sites[nxt]).localToGlobalTransform(env.gctx));
    auto r = voidProp(env, cur, *pl, dirTo(env, cur, t.sites[nxt].ref), cf);
    if (!r.ok()) return r.error();
    cur = *r;
    if (step < 0) noise(nxt);
  }
  auto pg = perigee(t.sites.at(to).ref);
  return voidProp(env, cur, *pg, dirTo(env, cur, t.sites.at(to).ref));
}

}  // namespace hpsacts::test::jprop
