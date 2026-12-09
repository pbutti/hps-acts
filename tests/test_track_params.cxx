// HpsTrackParams (LCIO helix <-> ACTS perigee parameters), plan section 3b, unit tests 1-3 plus checks of the
// conventions:
//  1. round trip LCIO -> ACTS -> LCIO over random helices, both charges, both B signs, all charge conventions
//  2. analytic Jacobians vs central finite differences
//  3. PCA position and momentum computed by hand from the helix (hps-java TrackUtils formulas) vs ACTS
//     position()/momentum()/charge()
//  + java_kalman_chain: a Kalman-frame helix (hps-java HelixState formulas) -> getLCSimParams -> ACTS, checks
//    position, momentum, charge and the bending direction by ACTS propagation in the HPS field orientation
//  + propagation_helper: ACTS propagation in a constant B_z to a displaced perigee vs the analytic helix pivot
//    transform (parameters and covariance), both B signs, forward and backward
#define BOOST_TEST_MODULE HpsTrackParams
#include "TestUtils.h"

#include "hpsacts/HpsTrackParams.h"

#include <Acts/MagneticField/ConstantBField.hpp>
#include <Acts/Surfaces/PerigeeSurface.hpp>
#include <Acts/Surfaces/PlaneSurface.hpp>

using namespace hpsacts;
namespace u = Acts::UnitConstants;

namespace {

const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
const Acts::MagneticFieldContext mctx;
constexpr double kPi = std::numbers::pi;

double wrap(double a) { return std::remainder(a, 2. * kPi); }

struct Gen {
  std::mt19937_64 rng{20261209};
  double uni(double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); }
  double sign() { return uni(0., 1.) < 0.5 ? -1. : 1.; }

  /// random helix; |omega| from p_T in [0.2, 4] GeV for the given |B| (native), charge sign of omega = wSign
  LcioHelix helix(double absB, double wSign, double tanLMax = 1.) {
    LcioHelix h;
    h.d0 = uni(-5., 5.);
    h.phi0 = uni(-kPi, kPi);
    h.omega = wSign * absB / uni(0.2, 4.);
    h.z0 = uni(-10., 10.);
    h.tanLambda = uni(-tanLMax, tanLMax);
    // covariance = D R D with a random correlation matrix R
    Acts::SquareMatrix<5> a;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j) a(i, j) = uni(-1., 1.);
    Acts::SquareMatrix<5> r = a * a.transpose() + 0.1 * Acts::SquareMatrix<5>::Identity();
    Acts::Vector<5> d;
    d << uni(0.05, 0.5), uni(1e-4, 1e-3), uni(1e-3, 1e-2) * std::abs(h.omega), uni(0.05, 0.5), uni(1e-4, 1e-3);
    Acts::SquareMatrix<5> c;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j) c(i, j) = d[i] * d[j] * r(i, j) / std::sqrt(r(i, i) * r(j, j));
    h.cov = packCov15(c);
    return h;
  }
  Acts::Vector3 point(double s) { return {uni(-s, s), uni(-s, s), uni(-s, s)}; }
};

const ChargeConvention kConventions[] = {ChargeConvention::FieldSign, ChargeConvention::OmegaSign,
                                         ChargeConvention::MinusOmegaSign};

/// expected charge, written out independently of chargeFactor()
double expectedCharge(ChargeConvention c, double omega, double bz) {
  const double so = omega > 0 ? 1. : -1.;
  switch (c) {
    case ChargeConvention::FieldSign: return so * (bz > 0 ? 1. : -1.);
    case ChargeConvention::OmegaSign: return so;
    case ChargeConvention::MinusOmegaSign: return -so;
  }
  return 0.;
}

/// max_ij |a_ij - b_ij| / sqrt(b_ii b_jj)
template <int N>
double normCovDiff(const Acts::SquareMatrix<N>& a, const Acts::SquareMatrix<N>& b) {
  double worst = 0.;
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j) worst = std::max(worst, std::abs(a(i, j) - b(i, j)) / std::sqrt(b(i, i) * b(j, j)));
  return worst;
}

/// covariance check: |a_ij - b_ij| <= rel * sqrt(b_ii b_jj)
template <int N>
void checkCov(const Acts::SquareMatrix<N>& a, const Acts::SquareMatrix<N>& b, double rel, const std::string& what) {
  double worst = 0.;
  int wi = 0, wj = 0;
  for (int i = 0; i < N; ++i) {
    for (int j = 0; j < N; ++j) {
      const double d = std::abs(a(i, j) - b(i, j)) / std::sqrt(b(i, i) * b(j, j));
      if (d > worst) {
        worst = d;
        wi = i;
        wj = j;
      }
    }
  }
  BOOST_TEST(worst <= rel, what << ": worst normalised covariance difference " << worst << " > " << rel << " at ("
                                << wi << "," << wj << "): " << a(wi, wj) << " vs " << b(wi, wj));
}

/// Analytic LCIO helix pivot transform P0 -> P1 (B along z, no material). Independent of the library:
/// centre C = P0 + (d0 - 1/omega) n(phi0), n(phi) = (-sin phi, cos phi); phi(s) = phi0 - omega s.
Acts::Vector<5> pivotTransform(const Acts::Vector<5>& h, const Acts::Vector3& p0, const Acts::Vector3& p1) {
  const double d0 = h[0], phi0 = h[1], w = h[2], z0 = h[3], t = h[4];
  const Acts::Vector2 n0(-std::sin(phi0), std::cos(phi0));
  const Acts::Vector2 c = p0.head<2>() + (d0 - 1. / w) * n0;
  const Acts::Vector2 d = p1.head<2>() - c;
  const double sg = w > 0 ? 1. : -1.;
  const Acts::Vector2 n1 = sg * d / d.norm();
  const double phi1 = std::atan2(-n1.x(), n1.y());
  const double s = -wrap(phi1 - phi0) / w;
  Acts::Vector<5> out;
  out << 1. / w - sg * d.norm(), phi1, w, p0.z() + z0 + t * s - p1.z(), t;
  return out;
}

/// Point of the analytic LCIO helix at signed transverse arc length s from the PCA (same geometry as above).
Acts::Vector3 helixPoint(const Acts::Vector<5>& h, const Acts::Vector3& p0, double s) {
  const double d0 = h[0], phi0 = h[1], w = h[2], z0 = h[3], t = h[4];
  const double phi = phi0 - w * s;
  const Acts::Vector2 c = p0.head<2>() + (d0 - 1. / w) * Acts::Vector2(-std::sin(phi0), std::cos(phi0));
  const Acts::Vector2 xy = c + (1. / w) * Acts::Vector2(-std::sin(phi), std::cos(phi));
  return {xy.x(), xy.y(), p0.z() + z0 + t * s};
}

}  // namespace

BOOST_AUTO_TEST_CASE(cov15_packing) {
  // LCIO TrackState.aid:80-83: cov(d0,d0), cov(phi,d0), cov(phi,phi), cov(omega,d0), ...
  std::array<double, 15> p{};
  for (int k = 0; k < 15; ++k) p[k] = k + 1;
  const auto c = unpackCov15(p);
  BOOST_TEST(c(0, 0) == 1.);
  BOOST_TEST(c(1, 0) == 2.);
  BOOST_TEST(c(1, 1) == 3.);
  BOOST_TEST(c(2, 0) == 4.);
  BOOST_TEST(c(2, 2) == 6.);
  BOOST_TEST(c(3, 0) == 7.);
  BOOST_TEST(c(4, 0) == 11.);
  BOOST_TEST(c(4, 4) == 15.);
  BOOST_TEST(c(0, 4) == 11.);
  BOOST_TEST((packCov15(c) == p));
}

// ---- 1. round trip -------------------------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(round_trip) {
  Gen g;
  int n = 0;
  for (ChargeConvention conv : kConventions) {
    for (double bSign : {-1., 1.}) {
      for (double wSign : {-1., 1.}) {
        for (int i = 0; i < 250; ++i, ++n) {
          const double bz = bSign * g.uni(0.3, 1.5) * u::T;
          const LcioHelix h = g.helix(std::abs(bz), wSign);
          const Acts::Vector3 pivot = g.point(500.);
          LcioToActsConfig cfg;
          cfg.charge = conv;
          cfg.time = g.uni(-50., 50.) * u::ns;
          const auto bp = lcioToActs(h, pivot, bz, cfg);

          BOOST_TEST(bp.referenceSurface().type() == Acts::Surface::Perigee);
          BOOST_TEST((bp.referenceSurface().center(gctx) - pivot).norm() <= 1e-12);
          BOOST_TEST(bp.charge() == expectedCharge(conv, h.omega, bz));
          BOOST_TEST(bp.time() == cfg.time);
          BOOST_TEST((*bp.covariance())(Acts::eBoundTime, Acts::eBoundTime) == cfg.timeVariance);

          const LcioHelix back = actsToLcio(bp, bz, gctx, conv);
          HPSACTS_CHECK_ABS(back.d0, h.d0, 1e-12);
          HPSACTS_CHECK_ABS(back.z0, h.z0, 1e-12);
          HPSACTS_CHECK_ABS(wrap(back.phi0 - h.phi0), 0., 1e-12);
          HPSACTS_CHECK_ABS(back.omega / h.omega, 1., 1e-12);
          HPSACTS_CHECK_ABS(back.tanLambda, h.tanLambda, 1e-12);
          checkCov<5>(unpackCov15(back.cov), unpackCov15(h.cov), 1e-10, "round trip");
        }
      }
    }
  }
  BOOST_TEST_MESSAGE("round trip: " << n << " helices");

  // invalid inputs
  const LcioHelix h = g.helix(0.85 * u::T, 1.);
  BOOST_CHECK_THROW(lcioToActs(h, Acts::Vector3::Zero(), 0.), std::invalid_argument);
  LcioHelix straight = h;
  straight.omega = 0.;
  BOOST_CHECK_THROW(lcioToActs(straight, Acts::Vector3::Zero(), -0.85 * u::T), std::invalid_argument);
  auto plane = Acts::CurvilinearSurface(Acts::Vector3::Zero(), Acts::Vector3::UnitX()).planeSurface();
  Acts::BoundVector bv = Acts::BoundVector::Zero();
  bv[Acts::eBoundTheta] = kPi / 2;
  bv[Acts::eBoundQOverP] = 1.;
  Acts::BoundTrackParameters onPlane(plane, bv, std::nullopt, Acts::ParticleHypothesis::electron());
  BOOST_CHECK_THROW(actsToLcio(onPlane, -0.85 * u::T, gctx), std::invalid_argument);
  Acts::Transform3 rotated = Acts::Transform3::Identity();
  rotated.rotate(Acts::AngleAxis3(0.1, Acts::Vector3::UnitX()));
  Acts::BoundTrackParameters onTilted(Acts::Surface::makeShared<Acts::PerigeeSurface>(rotated), bv, std::nullopt,
                                      Acts::ParticleHypothesis::electron());
  BOOST_CHECK_THROW(actsToLcio(onTilted, -0.85 * u::T, gctx), std::invalid_argument);
}

// ---- 2. Jacobians vs finite differences ----------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(jacobian_finite_differences) {
  Gen g;
  double worstFwd = 0., worstInv = 0., worstId = 0.;
  for (ChargeConvention conv : kConventions) {
    for (double bSign : {-1., 1.}) {
      for (double wSign : {-1., 1.}) {
        for (int i = 0; i < 100; ++i) {
          const double bz = bSign * g.uni(0.3, 1.5) * u::T;
          const Acts::Vector<5> h = helixVector(g.helix(std::abs(bz), wSign));

          // forward
          const Acts::Matrix<6, 5> j = lcioToBoundJacobian(h, bz, conv);
          const Acts::Vector<5> step(1e-5, 1e-6, 1e-6 * std::abs(h[2]), 1e-5, 1e-6);
          Acts::Matrix<6, 5> jfd;
          for (int k = 0; k < 5; ++k) {
            Acts::Vector<5> hp = h, hm = h;
            hp[k] += step[k];
            hm[k] -= step[k];
            Acts::BoundVector diff = lcioToBoundVector(hp, bz, conv) - lcioToBoundVector(hm, bz, conv);
            diff[Acts::eBoundPhi] = wrap(diff[Acts::eBoundPhi]);
            jfd.col(k) = diff / (2. * step[k]);
          }
          for (int r = 0; r < 6; ++r)
            for (int k = 0; k < 5; ++k)
              worstFwd = std::max(worstFwd, std::abs(j(r, k) - jfd(r, k)) / (jfd.row(r).cwiseAbs().maxCoeff() + 1e-300));

          // inverse
          const Acts::BoundVector b = lcioToBoundVector(h, bz, conv, 3.);
          const Acts::Matrix<5, 6> ji = boundToLcioJacobian(b, bz, conv);
          Acts::BoundVector bstep;
          bstep << 1e-5, 1e-5, 1e-6, 1e-6, 1e-6 * std::abs(b[Acts::eBoundQOverP]), 1e-3;
          Acts::Matrix<5, 6> jifd;
          for (int k = 0; k < 6; ++k) {
            Acts::BoundVector bp = b, bm = b;
            bp[k] += bstep[k];
            bm[k] -= bstep[k];
            Acts::Vector<5> diff = boundVectorToLcio(bp, bz, conv) - boundVectorToLcio(bm, bz, conv);
            diff[1] = wrap(diff[1]);
            jifd.col(k) = diff / (2. * bstep[k]);
          }
          for (int r = 0; r < 5; ++r)
            for (int k = 0; k < 6; ++k)
              worstInv = std::max(worstInv,
                                  std::abs(ji(r, k) - jifd(r, k)) / (jifd.row(r).cwiseAbs().maxCoeff() + 1e-300));

          // inverse * forward = 1
          worstId = std::max(worstId, (ji * j - Acts::SquareMatrix<5>::Identity()).cwiseAbs().maxCoeff());
        }
      }
    }
  }
  BOOST_TEST_MESSAGE("Jacobian vs FD: worst rel. difference forward " << worstFwd << ", inverse " << worstInv
                                                                    << "; |Jinv J - 1| " << worstId);
  BOOST_TEST(worstFwd <= 1e-7);
  BOOST_TEST(worstInv <= 1e-7);
  BOOST_TEST(worstId <= 1e-12);
}

// ---- 3. PCA position and momentum by hand --------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(pca_by_hand) {
  // hps-java TrackUtils.java:451-469 (x0 = -d0 sin phi0, y0 = d0 cos phi0) and :2004-2012
  // (p_T = |B fieldConversion / omega|, p = p_T (cos phi0, sin phi0, tanL)), fieldConversion = 2.99792458e-4.
  Gen g;
  for (ChargeConvention conv : kConventions) {
    for (double bSign : {-1., 1.}) {
      for (double wSign : {-1., 1.}) {
        for (int i = 0; i < 100; ++i) {
          const double bTesla = bSign * g.uni(0.3, 1.5);
          const LcioHelix h = g.helix(std::abs(bTesla) * u::T, wSign);
          const Acts::Vector3 pivot = g.point(500.);
          LcioToActsConfig cfg;
          cfg.charge = conv;
          const auto bp = lcioToActs(h, pivot, bTesla * u::T, cfg);

          const Acts::Vector3 pca =
              pivot + Acts::Vector3(-h.d0 * std::sin(h.phi0), h.d0 * std::cos(h.phi0), h.z0);
          const double pt = std::abs(bTesla * 2.99792458e-4 / h.omega);
          const Acts::Vector3 mom(pt * std::cos(h.phi0), pt * std::sin(h.phi0), pt * h.tanLambda);

          BOOST_TEST((bp.position(gctx) - pca).norm() <= 1e-9, "position " << bp.position(gctx).transpose()
                                                                            << " vs " << pca.transpose());
          BOOST_TEST((bp.momentum() - mom).norm() <= 1e-12 * mom.norm(),
                     "momentum " << bp.momentum().transpose() << " vs " << mom.transpose());
          BOOST_TEST(bp.charge() == expectedCharge(conv, h.omega, bTesla));
          // the perigee condition: (PCA - pivot) is perpendicular to the transverse momentum
          HPSACTS_CHECK_ABS((pca - pivot).head<2>().dot(mom.head<2>()), 0., 1e-9);
        }
      }
    }
  }
}

// ---- Kalman helix (hps-java) -> getLCSimParams -> ACTS --------------------------------------------------------
BOOST_AUTO_TEST_CASE(java_kalman_chain) {
  // Kalman frame (x,y,z)_kal = (x_det, z_det, -y_det) (KalmanInterface.java:275-278), B along +z_kal; the
  // tracking frame is (x,y,z)_trk = (y,x,-z)_kal (KalmanInterface.java:290-296), so B_z,trk = -|B|.
  // Kalman helix a = (drho, phiK, K, dz, tanlK), K = Q/p_T, alpha = 1/(c|B|):
  //   atPhi: x = X0 + (drho + alpha/K) cos(phiK) - (alpha/K) cos(phiK + phi), y likewise with sin,
  //          z = Z0 + dz - (alpha/K) tanlK phi                    (HelixState.java:112-117)
  //   getMom: p = (-sin(phiK + phi), cos(phiK + phi), tanlK) / |K|  (HelixState.java:162-167)
  //   Q = sign(K)                                                    (HelixState.java:361)
  // getLCSimParams: d0 = drho, phi0 = -phiK, omega = -K/alpha, z0 = -dz, tanL = -tanlK (KalmanInterface.java:737-747)
  Gen g;
  auto toTrk = [](const Acts::Vector3& k) { return Acts::Vector3(k.y(), k.x(), -k.z()); };
  for (int i = 0; i < 400; ++i) {
    const double absBT = g.uni(0.3, 1.5);
    const double absB = absBT * u::T;
    const double alpha = 1. / absB;  // native units: R = alpha / |K|
    const double drho = g.uni(-3., 3.), phiK = g.uni(-kPi, kPi), dz = g.uni(-5., 5.), tanlK = g.uni(-0.5, 0.5);
    const double K = g.sign() / g.uni(0.3, 4.);
    const Acts::Vector3 x0kal = g.point(300.);

    auto atPhi = [&](double phi) {
      return Acts::Vector3(x0kal.x() + (drho + alpha / K) * std::cos(phiK) - (alpha / K) * std::cos(phiK + phi),
                           x0kal.y() + (drho + alpha / K) * std::sin(phiK) - (alpha / K) * std::sin(phiK + phi),
                           x0kal.z() + dz - (alpha / K) * tanlK * phi);
    };
    const Acts::Vector3 pKal = Acts::Vector3(-std::sin(phiK), std::cos(phiK), tanlK) / std::abs(K);

    LcioHelix h;
    h.d0 = drho;
    h.phi0 = -phiK;
    h.omega = -K / alpha;
    h.z0 = -dz;
    h.tanLambda = -tanlK;
    h.cov = packCov15(Acts::SquareMatrix<5>::Identity() * 1e-6);
    const double bzTrk = -absB;
    const auto bp = lcioToActs(h, toTrk(x0kal), bzTrk);  // default convention FieldSign

    BOOST_TEST((bp.position(gctx) - toTrk(atPhi(0.))).norm() <= 1e-9);
    BOOST_TEST((bp.momentum() - toTrk(pKal)).norm() <= 1e-12 * pKal.norm());
    BOOST_TEST(bp.charge() == (K > 0 ? 1. : -1.));

    // bending: a point 0.3 rad further along the flight direction (dphi has the sign of -K) must be on the
    // ACTS trajectory in B_trk = (0, 0, -|B|)
    const Acts::Vector3 ahead = toTrk(atPhi(-(K > 0 ? 1. : -1.) * 0.3));
    auto field = std::make_shared<Acts::ConstantBField>(Acts::Vector3(0., 0., bzTrk));
    PerigeePropagationConfig pc;
    pc.stepTolerance = 1e-7;
    pc.surfaceTolerance = 1e-8;  // loc1 is read at the stopping point (off by ~tanL * surfaceTolerance)
    auto res = propagateToPerigee(bp, ahead, field, gctx, mctx, pc);
    BOOST_REQUIRE(res.ok());
    HPSACTS_CHECK_ABS(res->parameters()[Acts::eBoundLoc0], 0., 1e-5);
    HPSACTS_CHECK_ABS(res->parameters()[Acts::eBoundLoc1], 0., 1e-5);
  }
}

// ---- propagation helper vs analytic helix --------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(propagation_helper) {
  Gen g;
  double worstD0 = 0., worstZ0 = 0., worstPhi = 0., worstW = 0., worstT = 0.;
  int n = 0;
  double worstCov = 0., worstCovOnTrack = 0.;
  for (bool onTrack : {false, true}) {
  for (double bSign : {-1., 1.}) {
    for (double wSign : {-1., 1.}) {
      for (double dirSign : {1., -1.}) {
        for (int i = 0; i < 50; ++i, ++n) {
          const double bz = bSign * g.uni(0.5, 1.2) * u::T;
          const LcioHelix h = g.helix(std::abs(bz), wSign, 0.2);
          const Acts::Vector3 p0 = g.point(20.);
          const auto bp = lcioToActs(h, p0, bz);

          // perigee reference 50-300 mm downstream (dirSign > 0) or upstream of the PCA:
          //  - !onTrack: on the tangent line, a few mm off -> |d0| at the new perigee up to tens of mm
          //  - onTrack: on the helix itself, 10 um off -> d0 ~ 0 at the new perigee
          const Acts::Vector3 pca = bp.position(gctx);
          const Acts::Vector3 t(std::cos(h.phi0), std::sin(h.phi0), 0.);
          const Acts::Vector3 nrm(-std::sin(h.phi0), std::cos(h.phi0), 0.);
          const double len = dirSign * g.uni(50., 300.);
          const Acts::Vector3 p1 =
              onTrack ? Acts::Vector3(helixPoint(helixVector(h), p0, len) + g.uni(-0.01, 0.01) * nrm)
                      : Acts::Vector3(pca + len * t + g.uni(-3., 3.) * nrm + Acts::Vector3(0., 0., g.uni(-5., 5.)));

          auto field = std::make_shared<Acts::ConstantBField>(Acts::Vector3(0., 0., bz));
          PerigeePropagationConfig pc;  // bz from the field provider, default charge rule
          pc.stepTolerance = 1e-7;
          auto res = propagateToLcio(bp, p1, field, gctx, mctx, pc);
          BOOST_REQUIRE(res.ok());

          const Acts::Vector<5> h0 = helixVector(h);
          const Acts::Vector<5> exp = pivotTransform(h0, p0, p1);
          worstD0 = std::max(worstD0, std::abs(res->d0 - exp[0]));
          worstPhi = std::max(worstPhi, std::abs(wrap(res->phi0 - exp[1])));
          worstW = std::max(worstW, std::abs(res->omega / exp[2] - 1.));
          worstZ0 = std::max(worstZ0, std::abs(res->z0 - exp[3]));
          worstT = std::max(worstT, std::abs(res->tanLambda - exp[4]));

          // covariance: numerical Jacobian of the analytic pivot transform
          Acts::SquareMatrix<5> jp;
          const Acts::Vector<5> step(1e-4, 1e-6, 1e-5 * std::abs(h.omega), 1e-4, 1e-6);
          for (int k = 0; k < 5; ++k) {
            Acts::Vector<5> hp = h0, hm = h0;
            hp[k] += step[k];
            hm[k] -= step[k];
            Acts::Vector<5> diff = pivotTransform(hp, p0, p1) - pivotTransform(hm, p0, p1);
            diff[1] = wrap(diff[1]);
            jp.col(k) = diff / (2. * step[k]);
          }
          const Acts::SquareMatrix<5> covExp = jp * unpackCov15(h.cov) * jp.transpose();
          // ACTS's covariance transport to a perigee is approximate at large |d0 * omega| of the target perigee:
          // the exact (finite-difference over full ACTS propagations) Jacobian agrees with the analytic one, the
          // transported covariance deviates by up to ~0.2 |d0 omega| (seen: 1.5e-2 at d0 omega = 0.09). Hence the
          // |d0 omega| term in the tolerance; the on-track cases (d0 ~ 0) test the 1e-5 part.
          const double tol = 1e-5 + 0.3 * std::abs(exp[0] * exp[2]);
          const double dc = normCovDiff<5>(unpackCov15(res->cov), covExp);
          (onTrack ? worstCovOnTrack : worstCov) = std::max(onTrack ? worstCovOnTrack : worstCov, dc);
          checkCov<5>(unpackCov15(res->cov), covExp, tol, "propagated covariance");
        }
      }
    }
  }
  }
  BOOST_TEST_MESSAGE("propagated covariance: worst normalised difference " << worstCov << " (displaced), "
                                                                           << worstCovOnTrack << " (on track)");
  BOOST_TEST(worstCovOnTrack <= 1e-5);
  BOOST_TEST_MESSAGE("propagation vs analytic helix (" << n << " tracks): worst |dd0| " << worstD0 << " mm, |dz0| "
                                                      << worstZ0 << " mm, |dphi| " << worstPhi << ", |domega/omega| "
                                                      << worstW << ", |dtanL| " << worstT);
  BOOST_TEST(worstD0 <= 1e-4);
  BOOST_TEST(worstZ0 <= 1e-4);
  BOOST_TEST(worstPhi <= 1e-6);
  BOOST_TEST(worstW <= 1e-9);
  BOOST_TEST(worstT <= 1e-9);

  // the wrong charge rule must fail the comparison (sensitivity of the test)
  const double bz = -0.85 * u::T;
  const LcioHelix h = g.helix(std::abs(bz), 1., 0.1);
  const Acts::Vector3 p0 = Acts::Vector3::Zero();
  LcioToActsConfig wrong;
  wrong.charge = ChargeConvention::OmegaSign;  // = opposite of FieldSign for B_z < 0
  const auto bp = lcioToActs(h, p0, bz, wrong);
  const Acts::Vector3 p1 = bp.position(gctx) + 300. * Acts::Vector3(std::cos(h.phi0), std::sin(h.phi0), 0.);
  auto field = std::make_shared<Acts::ConstantBField>(Acts::Vector3(0., 0., bz));
  PerigeePropagationConfig pc;
  pc.charge = ChargeConvention::OmegaSign;
  auto res = propagateToLcio(bp, p1, field, gctx, mctx, pc);
  BOOST_REQUIRE(res.ok());
  const Acts::Vector<5> exp = pivotTransform(helixVector(h), p0, p1);
  BOOST_TEST(std::abs(res->d0 - exp[0]) > 1., "wrong charge rule: d0 " << res->d0 << " vs " << exp[0]);
}

