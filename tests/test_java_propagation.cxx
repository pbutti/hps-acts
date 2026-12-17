// ACTS propagation vs hps-java's smoothed Kalman track states (plan: HPS_ACTS_SEQUENCER_PLAN.md, section 3b,
// "Propagation tests against Java's smoothed states"). The conventions and the hps-java model reproduced here are
// described in JavaPropagation.h.
//
// Classes (every comparison is made on a perigee at the Java state's reference point, in LCIO parameters with the
// Java state's bLocal; pulls in units of the Java sigma, covariance as diagonal ratios ACTS / Java):
//  1. pure transport (EigenStepper, field map, no navigator, no material):
//     S_in -> AtTarget: Java's RK adds no noise toward the target from layer 1.
//       - parameters: ACTS and Java solve the same equation of motion: agree to 1e-2 sigma (measured: 2e-3).
//       - covariance: emulateJavaStepper (Java's piecewise-helix transport) reproduces Java's AtPerigee covariance to
//         5e-3 (measured 2e-3). ACTS's own RK covariance differs from Java's only by Java's first-order field
//         integration (phi0 variance 0.7% smaller in ACTS): checked with bands, on tracks whose S_in is in layer 1.
//     S_out -> AtCalorimeter: parameters (Java: RK, no material effect on the mean) agree to 0.03 sigma (0.008);
//       omega variance 1e-3 (no energy loss anywhere); tanLambda variance with the hps-java "yScat" noise
//       (emulateJavaRk) in a band. The d0, phi0 and z0 variances at the ECAL are NOT checked: Java's covariance is at
//       the plane origin (1448, 0, 0), not at the intercept, in the tilted fringe field; the emulation reproduces
//       d0 to 5% and phi0 to 15% but z0 only to a factor 2 (open question, reported).
//  2. hit state -> hole state with the navigator and multiple scattering (no energy loss):
//     S_first -> S_in (inner holes) and S_last -> S_out (outer holes).
//       - emulateJavaKF (Java's single helix per site interval + Java's noise at the Java sites) reproduces the Java
//         hole states: parameters to 0.03 sigma (measured 1e-3 outer, 0.022 inner), covariance in bands. This pins the conventions (state before its
//         own scattering, x/X0 per site, Highland without beta).
//       - ACTS (exact RK + ACTS material on the sensors actually crossed): parameters within 1 sigma (measured 0.77;
//         the difference is Java's single-helix approximation, which emulateJavaKF reproduces); covariance in bands
//         on "clean" tracks, where ACTS crosses exactly the sensors of the Java hole sites (on the others Java adds
//         noise for sensors the track misses; the ACTS covariance is then smaller and not compared).
//  3. full chain through material: S_first -> AtTarget, S_last -> AtCalorimeter (navigator + MS). No-hole tracks
//     as class 1; tracks with holes: parameters within 1 sigma, omega variance 1e-3, tanLambda variance in the
//     class-2 band on clean tracks.
//  4. mutations (must fail): charge rule OmegaSign (class 1), a single plateau bLocal for all states (class 1),
//     multiple scattering off (class 2 and 3 on clean tracks with holes).
//  M1: per sensor, silicon thickness = hps-java's, x/X0 ACTS/Java - 1 = +2.9e-4 (X0 93.661 vs 93.688 mm).
//
// Inputs (options after "--"): --geometry <v10-dev geometry JSON> --fieldmap <map .dat> and either
//   --fixture <tests/data/java_propagation_fixture.txt>   (tools/java_propagation_fixture.cxx; every check must hold
//                                                          for every fixture track), or
//   --slcio <recon.slcio> [--events N]                     (whole file: the checks that have known outliers on the
//                                                          full sample allow the measured number of them, listed in
//                                                          kAllowedOnFile).
// A missing input prints "HPSACTS_SKIP" and exits with 77.
//
// Bands: the measured range on muon_filt_readout_recon.slcio (4430 tracks, 2026-12-09) with margin; the measured
// ranges are quoted next to each band.
#define BOOST_TEST_MODULE HpsJavaPropagation
#define BOOST_TEST_NO_MAIN
#include "JavaPropagation.h"

#include <Acts/Definitions/Common.hpp>
#include <Acts/Definitions/Direction.hpp>
#include <Acts/Material/ISurfaceMaterial.hpp>

#include <cstdio>
#include <iostream>

namespace T = hpsacts::test;
namespace J = hpsacts::test::jprop;

namespace {

struct Inputs {
  std::string geometry, fieldmap, fixture, slcio;
  long events = -1;
  bool fileMode() const { return !slcio.empty(); }
};
Inputs gIn;

// ------------------------------------------------------------------------------------------------ bands
struct Band {
  double lo, hi;
};
// class 1
constexpr double kC1TargetPull = 1e-2;      // max |pull|; measured 1.9e-3
constexpr double kC1TargetDz = 0.5e-3;      // |dd0|, |dz0| (mm); measured 0.014 um (0.15 um, one misreconstructed)
constexpr Band kC1EmulCov{0.995, 1.005};    // emulateJavaStepper vs AtPerigee, all five; measured 0.9979-1.0010
constexpr Band kC1RkOmegaTanL{0.999, 1.001};// ACTS RK vs AtTarget, L1 start; measured 1.0000
constexpr Band kC1RkD0{0.985, 1.012};       // measured 0.9919-1.0079 (d0-phi0 correlation of the phi0 effect)
constexpr Band kC1RkZ0{0.96, 1.02};         // measured 0.9681-1.0086
constexpr Band kC1RkPhi0{0.96, 1.005};      // Java's first-order field integration; measured 0.9704-1.002
constexpr double kC1CalPull = 0.03;         // measured 0.008
constexpr double kC1CalDd0 = 10e-3, kC1CalDz0 = 20e-3;  // mm; measured 3.4 um, 7.7 um
constexpr Band kOmega{0.999, 1.001};        // omega variance wherever no energy loss and no field difference
constexpr Band kC1CalTanL{0.93, 1.05};      // emulateJavaRk vs AtCalorimeter; measured 0.95-1.017
// class 2
constexpr double kC2KfPull = 0.03;          // emulateJavaKF; measured 1.1e-3 outer, 0.022 inner (+1 track 0.13)
constexpr double kC2ActsPull = 1.0;         // ACTS vs Java; measured 0.77
constexpr Band kC2D0{0.96, 1.03};           // measured clean 0.970-1.013; emulateJavaKF 0.999-1.001
constexpr Band kC2Omega{0.97, 1.01};        // measured 0.9734-1.004 (inner), 0.9996-1.000 (outer)
constexpr Band kC2Phi0{0.97, 1.04};         // measured clean 0.978-1.035
constexpr Band kC2TanLInner{0.95, 1.30};    // measured clean 0.991-1.24 (+ one track 7.8, open question)
constexpr Band kC2TanLOuter{0.95, 1.10};    // measured clean 0.975-1.067; emulateJavaKF 0.987-1.017
constexpr Band kC2Z0{0.88, 1.12};           // measured clean 0.894-1.10; emulateJavaKF 0.915-1.082
// class 3 (holed): parameters kC2ActsPull, omega kC2Omega, tanLambda kC2TanLInner/Outer on clean tracks
// mutations: the class-1/2 checks must fail on every eligible track
constexpr double kPlateauB = 0.8504;        // T, the plateau |B_z| (instead of each state's bLocal)

/// File mode: checks with known outliers on the full sample (number allowed). Everything else: 0.
/// Allowed failures on the whole file (the covariance checks skip mis-reconstructed tracks: see covChecked).
const std::map<std::string, long> kAllowedOnFile = {
    // event 231: p = 0.17 GeV (MC 3.4 GeV), the ECAL intercept at y = -1480 mm: the stepper runs out of steps
    {"c1_cal/propagated", 1},
    {"c1_cal_javark/propagated", 1},
    {"c3_last_cal_holes/propagated", 1},
    // event 2061 (inner hole, 11 sites): Java's S_in tanLambda variance 7.8x smaller than ACTS's and than
    // emulateJavaKF's (open question)
    {"c2_first_in_clean/ratio_tanL", 1},
    {"c2_first_in_javakf/ratio_tanL", 1},
    {"c3_first_target_holes_clean/ratio_tanL", 1},
    // event 4480 (2 inner holes, 10 sites): tanLambda 0.13 sigma off, ACTS and emulateJavaKF alike (open question)
    {"c2_first_in_javakf/maxabspull", 1},
};

// ------------------------------------------------------------------------------------------------ check registry
struct Check {
  std::vector<double> vals;
  std::vector<std::string> fails;
  long n = 0;
  bool mustFail = false;
};
class Registry {
 public:
  /// value must be in [lo, hi] (or outside, for a mutation check)
  void band(const std::string& name, double v, Band b, const std::string& who, bool mustFail = false) {
    auto& c = m_checks[name];
    c.mustFail = mustFail;
    ++c.n;
    c.vals.push_back(v);
    const bool in = std::isfinite(v) && v >= b.lo && v <= b.hi;
    if (in == mustFail) {
      std::ostringstream o;
      o << who << ": " << v << (mustFail ? " inside " : " outside ") << "[" << b.lo << ", " << b.hi << "]";
      c.fails.push_back(o.str());
    }
  }
  void max(const std::string& name, double v, double tol, const std::string& who, bool mustFail = false) {
    band(name, v, {-1e300, tol}, who, mustFail);
  }
  /// recorded and printed, never a failure
  void note(const std::string& name, double v) {
    auto& c = m_checks[name];
    ++c.n;
    c.vals.push_back(v);
  }
  void ok(const std::string& name, bool good, const std::string& who) {
    band(name, good ? 1 : 0, {0.5, 1.5}, who);
  }
  void cmp(const std::string& name, const J::Cmp& c, double pullTol, const std::string& who, bool mustFail = false) {
    max(name + "/maxabspull", c.maxAbsPull(), pullTol, who + " " + c.str(), mustFail);
  }
  void ratios(const std::string& name, const J::Cmp& c, std::array<std::optional<Band>, 5> b,
              const std::string& who) {
    static const char* nm[5] = {"d0", "phi0", "omega", "z0", "tanL"};
    for (int i = 0; i < 5; ++i)
      if (b[i]) band(name + "/ratio_" + nm[i], c.ratio[i], *b[i], who + " " + c.str());
  }

  void finish() {
    for (auto& [name, c] : m_checks) {
      std::vector<double> v = c.vals;
      std::sort(v.begin(), v.end());
      auto q = [&](double f) { return v.empty() ? 0. : v[static_cast<size_t>(f * (v.size() - 1))]; };
      std::printf("%-48s n %6ld fail %5zu | min %-11.5g q01 %-11.5g med %-11.5g q99 %-11.5g max %-11.5g\n",
                  name.c_str(), c.n, c.fails.size(), q(0), q(0.01), q(0.5), q(0.99), q(1));
      long allowed = 0;
      if (gIn.fileMode() && !c.mustFail)
        if (auto it = kAllowedOnFile.find(name); it != kAllowedOnFile.end()) allowed = it->second;
      for (size_t k = 0; k < std::min<size_t>(c.fails.size(), 5); ++k) std::printf("    %s\n", c.fails[k].c_str());
      BOOST_TEST(static_cast<long>(c.fails.size()) <= allowed,
                 name << ": " << c.fails.size() << " of " << c.n << (c.mustFail ? " did not fail" : " failed")
                      << " (allowed " << allowed << ")" << (c.fails.empty() ? "" : "; first: " + c.fails.front()));
    }
    std::fflush(stdout);
  }

 private:
  std::map<std::string, Check> m_checks;
};

// ------------------------------------------------------------------------------------------------ data
J::Env& env() {
  static J::Env e(gIn.geometry, gIn.fieldmap);
  return e;
}
const std::vector<J::JTrack>& tracks() {
  static std::vector<J::JTrack> t = [] {
    auto v = gIn.fileMode() ? J::readSlcio(gIn.slcio, gIn.events) : J::readFixture(gIn.fixture);
    for (auto& tr : v) J::locate(env(), tr);
    std::printf("java_propagation: %zu tracks from %s\n", v.size(),
                (gIn.fileMode() ? gIn.slcio : gIn.fixture).c_str());
    return v;
  }();
  return t;
}

/// The settings for one test case (restored at the end of it).
struct WithSettings {
  explicit WithSettings(J::Settings s) : saved(env().set) { env().set = s; }
  ~WithSettings() { env().set = saved; }
  J::Settings saved;
};

// ------------------------------------------------------------------------------------------------ the classes
constexpr double kBeamX = -1.1;  // the target / perigee plane, x_trk

/// class 1, S_in -> AtTarget: ACTS RK parameters (and the plain RK covariance).
std::optional<J::Cmp> c1Target(const J::JTrack& t) {
  const auto& e = env();
  const auto start = J::toActs(e, t.sIn());
  auto r = J::voidProp(e, start, *J::perigee(t.target.ref), J::dirTo(e, start, t.target.ref));
  if (!r.ok()) return std::nullopt;
  return J::compare(e, *r, t.target);
}
/// class 1, S_out -> AtCalorimeter: ACTS RK, Java's yScat noise added (only the covariance differs).
std::optional<J::Cmp> c1Cal(const J::JTrack& t, bool javaNoise) {
  const auto& e = env();
  if (!javaNoise) {
    const auto start = J::toActs(e, t.sOut());
    auto r = J::voidProp(e, start, *J::perigee(t.cal.ref), J::dirTo(e, start, t.cal.ref));
    if (!r.ok()) return std::nullopt;
    return J::compare(e, *r, t.cal);
  }
  auto r = J::emulateJavaRk(e, t.sOut(), e.element(t.sOut()).spec().translation.x(), t.cal.ref.x(), t.cal.ref);
  if (!r.ok()) return std::nullopt;
  return J::compare(e, *r, t.cal);
}

struct HoleResult {
  std::optional<J::Cmp> cmp;
  bool clean = false;  // ACTS put material exactly on the sensors of the Java hole sites
  std::string error;
};
/// class 2: hit state -> hole state (inner: S_first -> S_in; outer: S_last -> S_out), navigator + MS.
HoleResult c2(const J::JTrack& t, bool inner) {
  const auto& e = env();
  HoleResult res;
  const J::JState& from = inner ? t.sFirst() : t.sLast();
  const J::JState& to = inner ? t.sIn() : t.sOut();
  auto start = J::onSensor(e, from);
  if (!start.ok()) {
    res.error = "onSensor: " + start.error().message() + " (" + e.element(from).spec().name +
                (from.inBounds ? ", inside" : ", outside") + " the sensor, plane distance " +
                std::to_string(from.planeDist) + " mm)";
    return res;
  }
  auto tgt = J::siteTarget(e, to);
  auto nr = J::navProp(e, *start, *tgt, inner ? Acts::Direction::Backward() : Acts::Direction::Forward());
  if (!nr.end) {
    res.error = "navigator: " + nr.error;
    return res;
  }
  auto back = J::toJavaPerigee(e, *nr.end, to);
  if (!back.ok()) {
    res.error = "to perigee: " + back.error().message();
    return res;
  }
  res.cmp = J::compare(e, *back, to);
  std::vector<int> java;
  if (inner)
    for (int k = 0; k < t.iFirst; ++k) java.push_back(t.sites[k].sensor);
  else
    for (size_t k = t.iLast; k + 1 < t.sites.size(); ++k) java.push_back(t.sites[k].sensor);
  auto acts = nr.materialSensors;
  std::sort(java.begin(), java.end());
  std::sort(acts.begin(), acts.end());
  res.clean = java == acts;
  if (!res.clean && std::getenv("JAVAPROP_DEBUG")) {
    std::printf("unclean %s %s: Java", t.name().c_str(), inner ? "inner" : "outer");
    for (int k : java) std::printf(" %s", e.geo.elements[k]->spec().name.c_str());
    std::printf(" | ACTS");
    for (int k : acts) std::printf(" %s", k < 0 ? "?" : e.geo.elements[k]->spec().name.c_str());
    std::printf(" | Java hole sites in bounds:");
    for (size_t k = 0; k < t.sites.size(); ++k)
      if ((inner && static_cast<int>(k) < t.iFirst) || (!inner && static_cast<int>(k) > t.iLast))
        std::printf(" %d", t.sites[k].inBounds);
    std::printf("\n");
  }
  return res;
}

/// class 3: S_first -> AtTarget (inward) or S_last -> AtCalorimeter (outward), navigator + MS.
HoleResult c3(const J::JTrack& t, bool target) {
  const auto& e = env();
  HoleResult res;
  const J::JState& from = target ? t.sFirst() : t.sLast();
  const J::JState& to = target ? t.target : t.cal;
  auto start = J::onSensor(e, from);
  if (!start.ok()) {
    res.error = "onSensor: " + start.error().message();
    return res;
  }
  auto nr = J::navProp(e, *start, *J::perigee(to.ref), target ? Acts::Direction::Backward() : Acts::Direction::Forward());
  if (!nr.end) {
    res.error = "navigator: " + nr.error;
    return res;
  }
  res.cmp = J::compare(e, *nr.end, to);
  // inward: the hole sites before S_first (S_first's own silicon is downstream of its state); outward: S_last and
  // every site after it, S_out included (the ECAL is beyond it)
  std::vector<int> java;
  if (target)
    for (int k = 0; k < t.iFirst; ++k) java.push_back(t.sites[k].sensor);
  else
    for (size_t k = t.iLast; k < t.sites.size(); ++k) java.push_back(t.sites[k].sensor);
  auto acts = nr.materialSensors;
  std::sort(java.begin(), java.end());
  std::sort(acts.begin(), acts.end());
  res.clean = java == acts;
  return res;
}

/// Covariance checks skip tracks that are mis-reconstructed vs MC (68 of 4430; the fixture's negative case): their
/// Java states are still helices (the parameter checks apply), but low-momentum, few-hit fits where Java's
/// approximations (first-order field steps, single helix per site interval) are no longer at the 1% level, e.g.
/// event 231, p = 0.17 GeV for a 3.4 GeV muon.
bool covChecked(const J::JTrack& t) { return !J::misreconstructed(t); }

bool startsInL1(const J::JTrack& t) {
  return J::nJavaNoiseLayers(J::javaStepperPlan(env(), env().element(t.sIn()).spec().translation.x(), kBeamX)) == 0;
}

}  // namespace

// ================================================================================================ test cases

BOOST_AUTO_TEST_CASE(m1_silicon_x0) {
  const auto& e = env();
  BOOST_TEST(e.geo.elements.size() == e.javaThickness.size());
  for (const auto& el : e.geo.elements) {
    const auto& sp = el->spec();
    const auto slab = hpsacts::sensorMaterialSlab(e.geo.spec, sp);
    const double tJava = e.javaThickness.at(sp.sensorId);
    HPSACTS_CHECK_ABS(slab.thickness(), tJava, 1e-6);
    // ACTS silicon X0 (rho 2.33) vs hps-java's 218.2 / 2.329 mm: +2.924e-4 for every sensor
    HPSACTS_CHECK_ABS(slab.thicknessInX0() / (tJava / J::kJavaX0) - 1, 2.924e-4, 1e-5);
  }
  // hps-java's yScat layers (KalmanPatRecHPS): 14, the bottom layer-1 plane first
  BOOST_TEST(e.javaYScat.size() == 14u);
}

BOOST_AUTO_TEST_CASE(m2_material_split) {
  // A sensor's slab is applied when the track LEAVES the sensor going forward (KalmanFitter PostUpdate; PreUpdate
  // gets nothing) and when it arrives going backward: hps-java's convention (a site state is the state before its
  // own sensor's scattering, see JavaPropagation.h), set by hpsacts::kSensorMaterialSplitFactor = 1. With the
  // opposite split the first sensor's scattering drops out of the perigee covariance: theta pull rms 1.40 -> 1.92,
  // sigma_theta ACTS/Java 1.01 -> 0.81 (docs/material_noise_preupdate_postupdate.md, section 0).
  using Mode = Acts::MaterialUpdateMode;
  const auto& e = env();
  const Acts::Vector2 lp = Acts::Vector2::Zero();
  for (const auto& el : e.geo.elements) {
    BOOST_TEST_CONTEXT(el->spec().name) {
      const Acts::ISurfaceMaterial* mat = el->surface().surfaceMaterial();
      BOOST_TEST_REQUIRE(mat != nullptr);
      const double full = mat->materialSlab(lp).thickness();
      BOOST_TEST(full > 0.);
      HPSACTS_CHECK_ABS(mat->materialSlab(lp, Acts::Direction::Forward(), Mode::PreUpdate).thickness(), 0., 1e-12);
      HPSACTS_CHECK_ABS(mat->materialSlab(lp, Acts::Direction::Forward(), Mode::PostUpdate).thickness(), full, 1e-12);
      HPSACTS_CHECK_ABS(mat->materialSlab(lp, Acts::Direction::Backward(), Mode::PreUpdate).thickness(), full, 1e-12);
      HPSACTS_CHECK_ABS(mat->materialSlab(lp, Acts::Direction::Backward(), Mode::PostUpdate).thickness(), 0., 1e-12);
    }
  }
}

BOOST_AUTO_TEST_CASE(fixture_content) {
  if (gIn.fileMode()) {
    BOOST_TEST_MESSAGE("file mode: no fixture content to check");
    return;
  }
  // the fixture covers what the selection promises: holes of each kind, both halves, one mis-reconstructed track
  int n[5] = {0, 0, 0, 0, 0}, top = 0, misreco = 0;
  for (const auto& t : tracks()) {
    ++n[(t.nInner() > 0) + 2 * (t.nOuter() > 0)];
    top += t.top();
    if (t.category.rfind("misreco", 0) == 0) {
      ++misreco;
      BOOST_TEST(J::misreconstructed(t), t.name() << " is not mis-reconstructed vs MC");
    } else {
      BOOST_TEST(!J::misreconstructed(t), t.name() << " is mis-reconstructed vs MC");
    }
  }
  BOOST_TEST(n[0] > 0);
  BOOST_TEST(n[1] > 0);
  BOOST_TEST(n[2] > 0);
  BOOST_TEST(n[3] > 0);
  BOOST_TEST(top > 0);
  BOOST_TEST(top < static_cast<int>(tracks().size()));
  BOOST_TEST(misreco == 1);
}

BOOST_AUTO_TEST_CASE(class1_transport) {
  Registry reg;
  const auto& e = env();
  for (const auto& t : tracks()) {
    const bool cov = covChecked(t);
    const std::string who = t.name();
    // S_in -> AtTarget
    auto c = c1Target(t);
    reg.ok("c1_target/propagated", c.has_value(), who);
    if (c) {
      reg.cmp("c1_target", *c, kC1TargetPull, who);
      reg.max("c1_target/abs_dd0", std::abs(c->d[0]), kC1TargetDz, who);
      reg.max("c1_target/abs_dz0", std::abs(c->d[3]), kC1TargetDz, who);
      if (cov && startsInL1(t)) reg.ratios("c1_target_rk", *c, {kC1RkD0, kC1RkPhi0, kC1RkOmegaTanL, kC1RkZ0, kC1RkOmegaTanL}, who);
    }
    // Java's covariance transport, emulated, at AtPerigee (the beam spot pivot of both)
    auto em = J::emulateJavaStepper(e, t.sIn(), e.element(t.sIn()).spec().translation.x(), kBeamX, t.perigee.ref);
    reg.ok("c1_perigee_javastepper/propagated", em.ok(), who);
    if (em.ok()) {
      const auto ce = J::compare(e, *em, t.perigee);
      if (cov) reg.ratios("c1_perigee_javastepper", ce, {kC1EmulCov, kC1EmulCov, kC1EmulCov, kC1EmulCov, kC1EmulCov}, who);
    }
    // S_out -> AtCalorimeter
    auto cc = c1Cal(t, false);
    reg.ok("c1_cal/propagated", cc.has_value(), who);
    if (cc) {
      reg.cmp("c1_cal", *cc, kC1CalPull, who);
      reg.max("c1_cal/abs_dd0", std::abs(cc->d[0]), kC1CalDd0, who);
      reg.max("c1_cal/abs_dz0", std::abs(cc->d[3]), kC1CalDz0, who);
      if (cov) reg.ratios("c1_cal", *cc, {std::nullopt, std::nullopt, kOmega, std::nullopt, std::nullopt}, who);
    }
    auto cr = c1Cal(t, true);
    reg.ok("c1_cal_javark/propagated", cr.has_value(), who);
    if (cov && cr) reg.ratios("c1_cal_javark", *cr, {std::nullopt, std::nullopt, kOmega, std::nullopt, kC1CalTanL}, who);
  }
  reg.finish();
}

BOOST_AUTO_TEST_CASE(class2_hole_states) {
  Registry reg;
  const auto& e = env();
  for (const auto& t : tracks()) {
    const bool cov = covChecked(t);
    for (const bool inner : {true, false}) {
      if ((inner ? t.nInner() : t.nOuter()) == 0) continue;
      const std::string key = inner ? "c2_first_in" : "c2_last_out";
      const std::string who = t.name();
      const J::JState& to = inner ? t.sIn() : t.sOut();
      const Band tanL = inner ? kC2TanLInner : kC2TanLOuter;
      // Java's KF, emulated
      auto ek = J::emulateJavaKF(e, t, inner ? t.iFirst : t.iLast, inner ? 0 : static_cast<int>(t.sites.size()) - 1);
      reg.ok(key + "_javakf/propagated", ek.ok(), who);
      if (ek.ok()) {
        const auto c = J::compare(e, *ek, to);
        reg.cmp(key + "_javakf", c, kC2KfPull, who);
        if (cov) reg.ratios(key + "_javakf", c, {kC2D0, kC2Phi0, kC2Omega, kC2Z0, tanL}, who);
      }
      // ACTS
      const auto r = c2(t, inner);
      reg.ok(key + "/propagated", r.cmp.has_value(), who + " " + r.error);
      if (!r.cmp) continue;
      reg.cmp(key, *r.cmp, kC2ActsPull, who);
      if (cov && r.clean) reg.ratios(key + "_clean", *r.cmp, {kC2D0, kC2Phi0, kC2Omega, kC2Z0, tanL}, who);
    }
  }
  reg.finish();
}

BOOST_AUTO_TEST_CASE(class3_full_chain) {
  Registry reg;
  for (const auto& t : tracks()) {
    const bool cov = covChecked(t);
    const std::string who = t.name();
    for (const bool target : {true, false}) {
      const bool holes = target ? t.nInner() > 0 : t.nOuter() > 0;
      const std::string key = std::string(target ? "c3_first_target" : "c3_last_cal") + (holes ? "_holes" : "_nohole");
      const auto r = c3(t, target);
      reg.ok(key + "/propagated", r.cmp.has_value(), who + " " + r.error);
      if (!r.cmp) continue;
      if (!holes) {  // = class 1, except S_last's own silicon on the way to the ECAL
        reg.note(key + "/material_as_java_sites", r.clean);
        if (target) {
          reg.cmp(key, *r.cmp, kC1TargetPull, who);
          if (cov && r.clean && startsInL1(t))
            reg.ratios(key, *r.cmp, {kC1RkD0, kC1RkPhi0, kC1RkOmegaTanL, kC1RkZ0, kC1RkOmegaTanL}, who);
        } else {
          reg.cmp(key, *r.cmp, kC1CalPull, who);
          if (cov) reg.ratios(key, *r.cmp, {std::nullopt, std::nullopt, kOmega, std::nullopt, std::nullopt}, who);
        }
      } else {
        reg.cmp(key, *r.cmp, kC2ActsPull, who);
        if (cov)
          reg.ratios(key, *r.cmp, {std::nullopt, std::nullopt, target ? kC2Omega : kOmega, std::nullopt, std::nullopt},
                     who);
        if (cov && target && r.clean)
          reg.ratios(key + "_clean", *r.cmp, {std::nullopt, std::nullopt, std::nullopt, std::nullopt, kC2TanLInner},
                     who);
      }
    }
  }
  reg.finish();
}

// ------------------------------------------------------------------------------------------------ class 4
BOOST_AUTO_TEST_CASE(class4_mutation_charge_rule) {
  WithSettings ws({hpsacts::ChargeConvention::OmegaSign, std::nullopt, true});
  Registry reg;
  for (const auto& t : tracks()) {
    auto c = c1Target(t);
    if (c) reg.cmp("mutation_omegasign/c1_target", *c, kC1TargetPull, t.name(), true);
    auto cc = c1Cal(t, false);
    if (cc) reg.cmp("mutation_omegasign/c1_cal", *cc, kC1CalPull, t.name(), true);
  }
  reg.finish();
}

BOOST_AUTO_TEST_CASE(class4_mutation_blocal) {
  WithSettings ws({hpsacts::ChargeConvention::FieldSign, kPlateauB, true});
  Registry reg;
  for (const auto& t : tracks()) {
    auto c = c1Target(t);
    if (c) reg.cmp("mutation_plateau_blocal/c1_target", *c, kC1TargetPull, t.name(), true);
    auto cc = c1Cal(t, false);
    if (cc) reg.cmp("mutation_plateau_blocal/c1_cal", *cc, kC1CalPull, t.name(), true);
  }
  reg.finish();
}

BOOST_AUTO_TEST_CASE(class4_mutation_material_off) {
  // the clean (track, side) pairs, decided with material on (the sensors crossed do not depend on it)
  std::vector<std::pair<const J::JTrack*, bool>> clean;
  for (const auto& t : tracks())
    for (const bool inner : {true, false})
      if (covChecked(t) && (inner ? t.nInner() : t.nOuter()) > 0 && c2(t, inner).clean) clean.emplace_back(&t, inner);
  BOOST_TEST(!clean.empty(), "no clean track with holes: the material mutation is not exercised");
  WithSettings ws({hpsacts::ChargeConvention::FieldSign, std::nullopt, false});
  Registry reg;
  for (const auto& [t, inner] : clean) {
    const auto r = c2(*t, inner);
    if (r.cmp)
      reg.band(std::string("mutation_material_off/") + (inner ? "c2_first_in" : "c2_last_out") + "_clean/ratio_tanL",
               r.cmp->ratio[4], inner ? kC2TanLInner : kC2TanLOuter, t->name(), true);
    if (inner)
      if (const auto r3 = c3(*t, true); r3.cmp)
        reg.band("mutation_material_off/c3_first_target_clean/ratio_tanL", r3.cmp->ratio[4], kC2TanLInner,
                 t->name(), true);
  }
  reg.finish();
}

// ================================================================================================ main
int main(int argc, char* argv[]) {
  auto opt = [&](const std::string& name) -> std::string {
    for (int i = 1; i + 1 < argc; ++i)
      if (argv[i] == "--" + name) return argv[i + 1];
    return "";
  };
  gIn.geometry = opt("geometry");
  gIn.fieldmap = opt("fieldmap");
  gIn.fixture = opt("fixture");
  gIn.slcio = opt("slcio");
  if (const auto ev = opt("events"); !ev.empty()) gIn.events = std::stol(ev);
  if (T::skipIfMissing(gIn.geometry, "geometry JSON") || T::skipIfMissing(gIn.fieldmap, "field map") ||
      (gIn.fileMode() ? T::skipIfMissing(gIn.slcio, "recon slcio")
                      : T::skipIfMissing(gIn.fixture, "fixture (tools/java_propagation_fixture.cxx)")))
    return 77;
  return boost::unit_test::unit_test_main(&init_unit_test, argc, argv);
}
