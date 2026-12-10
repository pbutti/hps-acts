// HpsTruthProtoTracks (truth proto tracks + truth-smeared seeds, sequencer plan section 3b,
// Component 4), unit tests. All synthetic, no files:
//   1. exact truth parameters at the perigee: vertex on the perigee plane (direct free->bound) vs
//      the hand-computed perigee geometry of LineSurface (d0, z0, phi, theta, q/p, t)
//   2. displaced vertex: constant-field propagation vs the analytic LCIO helix pivot transform
//      (the same machinery and tolerances as test_track_params::propagation_helper)
//   3. proto-track selection: minHits, sorting along the beam coordinate, shared measurements
//      skipped, no-truth measurements never selected, origins and statistics
//   4. smearing: reproducible for a fixed seed, no smearing reproduces the exact truth, and the
//      seed covariance is the configured (inflation * sigma)^2 diagonal
#define BOOST_TEST_MODULE HpsTruthProtoTracks
#include "TestUtils.h"

#include "hpsacts/HpsTrackParams.h"
#include "hpsacts/HpsTruthProtoTracks.h"

#include <Acts/MagneticField/ConstantBField.hpp>
#include <Acts/Surfaces/PerigeeSurface.hpp>

#include <random>

using namespace hpsacts;
namespace u = Acts::UnitConstants;

namespace {

const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
const Acts::MagneticFieldContext mctx;
constexpr double kPi = std::numbers::pi;

/// LCIO helix -> the truth particle at a point of that helix (inverse of what the seeding tests):
/// position and momentum on the analytic helix at transverse arc length s from the pivot, charge q.
struct OnHelix {
  Acts::Vector3 position;
  Acts::Vector3 momentum;
  double charge;
};

/// The LCIO helix geometry of test_track_params (HpsTrackParams.h, hps-java TrackUtils):
/// PCA in the xy plane = pivot + d0 n(phi0), centre = PCA - (1/omega) n(phi0),
/// phi(s) = phi0 - omega s; momentum direction = (cos phi, sin phi, tanL) / sqrt(1 + tanL^2).
OnHelix helixParticle(const Acts::Vector<5>& h, const Acts::Vector3& pivot, double s, double bz) {
  const double d0 = h[0], phi0 = h[1], w = h[2], t = h[4];
  const Acts::Vector2 n0(-std::sin(phi0), std::cos(phi0));
  const Acts::Vector2 c = pivot.head<2>() + (d0 - 1. / w) * n0;
  const double phi = phi0 - w * s;
  const Acts::Vector2 xy = c + (1. / w) * Acts::Vector2(-std::sin(phi), std::cos(phi));
  const double p = std::abs(bz) / std::abs(w) * std::sqrt(1. + t * t);  // |B|/|omega| in native units
  const Acts::Vector3 dir(std::cos(phi), std::sin(phi), t);
  return {Acts::Vector3(xy.x(), xy.y(), pivot.z() + h[3] + t * s), p * dir.normalized(),
          (w > 0 ? 1. : -1.) * (bz > 0 ? 1. : -1.)};
}

}  // namespace

// ---- exact truth at the perigee: vertex on the perigee plane -----------------------------------------------
BOOST_AUTO_TEST_CASE(exact_truth_at_perigee) {
  // momentum exactly along +x: the perigee plane normal is x, so any transverse vertex offset is
  // within the plane and the direct free->bound transform applies (this sample's geometry: tracks
  // along the beam = x_trk, perigee axis z_trk)
  const Acts::Vector3 beamSpot(-1.1, 0., 0.);
  TruthSeedParticle p;
  p.position = beamSpot + Acts::Vector3(0., 3., 2.);  // in the perigee plane: offset (0, 3, 2)
  p.momentum = Acts::Vector3(4., 0., 0.2);  // |p| = 4.005 GeV, theta = acos(0.0499...)
  p.charge = -1.;
  p.time = 7.5;

  auto params = truthParametersAtPerigee(p, beamSpot, Acts::ParticleHypothesis::muon(), gctx, mctx);
  const Acts::BoundVector b = params.parameters();
  // LineSurface::referenceFrame: col(0) = unitD0 = normalize(z x dir) = (0, 1, 0), col(1) = z axis
  HPSACTS_CHECK_ABS(b[Acts::eBoundLoc0], 3., 1e-9);   // (v - bs) . (0,1,0)
  HPSACTS_CHECK_ABS(b[Acts::eBoundLoc1], 2., 1e-9);   // (v - bs) . z
  HPSACTS_CHECK_ABS(b[Acts::eBoundPhi], 0., 1e-9);
  HPSACTS_CHECK_ABS(b[Acts::eBoundTheta], std::acos(0.2 / p.momentum.norm()), 1e-9);
  HPSACTS_CHECK_ABS(b[Acts::eBoundQOverP], -1. / p.momentum.norm(), 1e-12);
  HPSACTS_CHECK_ABS(b[Acts::eBoundTime], 7.5, 1e-9);
  BOOST_TEST(!params.covariance().has_value());
  BOOST_TEST(params.referenceSurface().center(gctx).isApprox(beamSpot));

  // degenerate: no momentum / no charge
  TruthSeedParticle bad;
  bad.charge = -1.;
  BOOST_CHECK_THROW(truthParametersAtPerigee(bad, beamSpot, Acts::ParticleHypothesis::muon(), gctx,
                                             mctx),
                    std::invalid_argument);
  bad.momentum = Acts::Vector3(1., 0., 0.);
  bad.charge = 0.;
  BOOST_CHECK_THROW(truthParametersAtPerigee(bad, beamSpot, Acts::ParticleHypothesis::muon(), gctx,
                                             mctx),
                    std::invalid_argument);
  // momentum along the perigee axis: no perigee defined
  bad.momentum = Acts::Vector3(0., 0., 1.);
  bad.charge = -1.;
  BOOST_CHECK_THROW(truthParametersAtPerigee(bad, beamSpot, Acts::ParticleHypothesis::muon(), gctx,
                                             mctx),
                    std::invalid_argument);

  // off-plane vertex without a field must throw
  TruthSeedParticle displaced;
  displaced.position = Acts::Vector3(50., 0., 0.);
  displaced.momentum = Acts::Vector3(1., 0.05, 0.);
  displaced.charge = -1.;
  BOOST_CHECK_THROW(truthParametersAtPerigee(displaced, beamSpot,
                                             Acts::ParticleHypothesis::muon(), gctx, mctx),
                    std::invalid_argument);
}

// ---- displaced vertex: propagation vs the analytic helix -----------------------------------------------------
BOOST_AUTO_TEST_CASE(displaced_vertex_propagation) {
  std::mt19937_64 rng{20261210};
  auto uni = [&rng](double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); };
  double worstD0 = 0., worstZ0 = 0., worstPhi = 0., worstTheta = 0., worstQop = 0.;
  int n = 0;
  for (double bSign : {-1., 1.}) {
    for (double wSign : {-1., 1.}) {
      for (int i = 0; i < 40; ++i, ++n) {
        // a helix around a perigee at the beam spot...
        const double bz = bSign * uni(0.5, 1.2) * u::T;
        Acts::Vector<5> h;
        h << uni(-5., 5.), uni(-kPi, kPi), wSign * std::abs(bz) / uni(0.2, 4.), uni(-10., 10.),
            uni(-0.2, 0.2);
        const Acts::Vector3 beamSpot(-1.1, uni(-1., 1.), uni(-1., 1.));
        // ...observed 50-300 mm of transverse arc length downstream: position and momentum there
        const OnHelix onTrack = helixParticle(h, beamSpot, uni(50., 300.), bz);
        TruthSeedParticle p;
        p.position = onTrack.position;
        p.momentum = onTrack.momentum;
        p.charge = onTrack.charge;
        p.time = 0.;

        auto field = std::make_shared<Acts::ConstantBField>(Acts::Vector3(0., 0., bz));
        auto params = truthParametersAtPerigee(p, beamSpot, Acts::ParticleHypothesis::muon(), gctx,
                                              mctx, field, 1e-4);
        const Acts::BoundVector b = params.parameters();
        // expected: the helix parameters themselves (ACTS native: loc0 = d0, loc1 = z0, phi =
        // phi0, theta = pi/2 - atan(tanL), q/p = q / (|B|/|omega| sqrt(1 + tanL^2)))
        const double qop =
            onTrack.charge / (std::abs(bz / h[2]) * std::sqrt(1. + h[4] * h[4]));
        worstD0 = std::max(worstD0, std::abs(b[Acts::eBoundLoc0] - h[0]));
        worstZ0 = std::max(worstZ0, std::abs(b[Acts::eBoundLoc1] - h[3]));
        worstPhi = std::max(worstPhi,
                            std::abs(std::remainder(b[Acts::eBoundPhi] - h[1], 2. * kPi)));
        worstTheta = std::max(worstTheta, std::abs(b[Acts::eBoundTheta] -
                                                   (kPi / 2. - std::atan(h[4]))));
        worstQop = std::max(worstQop, std::abs(b[Acts::eBoundQOverP] / qop - 1.));
      }
    }
  }
  BOOST_TEST_MESSAGE("propagated truth vs analytic helix (" << n << " tracks): worst |dd0| "
                                                           << worstD0 << " mm, |dz0| " << worstZ0
                                                           << " mm, |dphi| " << worstPhi
                                                           << ", |dtheta| " << worstTheta
                                                           << ", |d(q/p)/(q/p)| " << worstQop);
  BOOST_TEST(worstD0 <= 1e-3);
  BOOST_TEST(worstZ0 <= 1e-3);
  BOOST_TEST(worstPhi <= 1e-6);
  BOOST_TEST(worstTheta <= 1e-6);
  BOOST_TEST(worstQop <= 1e-9);
}

// ---- proto-track selection ------------------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(proto_track_selection) {
  TruthSeedingInput input;
  // valid seeds: momentum + charge (defaults are motionless and would fail the seeding)
  auto seedable = [] {
    TruthSeedParticle p;
    p.position = Acts::Vector3(-1.1, 0., 0.);
    p.momentum = Acts::Vector3(2., 0.1, 0.05);
    p.charge = -1.;
    return p;
  };
  input.particles = {seedable(), seedable(), seedable(), seedable()};
  // measurement beam coordinates in shuffled order: sorting must not follow the index
  input.measurementBeamX = {500., 100., 600., 200., 700., 300., 800.,   // 0..6
                           150., 650., 250.,                            // 7..9
                           550., 110., 660., 220., 770., 330., 880.,   // 10..16
                           999., 120., 50., 30.};                      // 17, 18, shared, no truth
  // particle 0 (barcode 1) and particle 2 (barcode 3): 7 measurements each + the shared
  // measurement 20 (in both lists, so in NO proto track)
  // particle 1 (barcode 2): 3 measurements -> below minHits = 6
  // particle 3 (barcode 4): none
  for (std::uint32_t m : {0, 1, 2, 3, 4, 5, 6}) {
    input.particleMeasurements.emplace_back(1, m);
  }
  for (std::uint32_t m : {10, 11, 12, 13, 14, 15, 16}) {
    input.particleMeasurements.emplace_back(3, m);
  }
  for (std::uint32_t m : {7, 8, 9}) {
    input.particleMeasurements.emplace_back(2, m);
  }
  input.particleMeasurements.emplace_back(1, 20);  // shared
  input.particleMeasurements.emplace_back(3, 20);
  // measurement 21 has no truth at all; 17 and 18 belong to nobody

  TruthSeedingConfig cfg;
  cfg.minHits = 6;
  cfg.beamSpot = Acts::Vector3(-1.1, 0., 0.);
  cfg.sigmaD0 = cfg.sigmaZ0 = cfg.sigmaPhi = cfg.sigmaTheta = cfg.sigmaRelP = 0.;

  TruthSeedingStats stats;
  auto result = makeTruthProtoTracks(input, cfg, gctx, mctx, 42, &stats);

  BOOST_TEST(stats.nParticles == 4u);
  BOOST_TEST(stats.nSharedMeasurements == 1u);       // measurement 3
  BOOST_TEST(stats.nWithoutMeasurements == 1u);      // particle 3
  BOOST_TEST(stats.nBelowMinHits == 1u);             // particle 1
  BOOST_TEST(stats.nProtoTracks == 2u);              // particles 0 and 2
  BOOST_TEST(result.protoTracks.size() == 2u);
  BOOST_TEST(result.initialParameters.size() == 2u);
  BOOST_TEST(result.origins.size() == 2u);

  // proto track of particle 0: its 7 exclusive measurements, sorted by beam coordinate
  // beamX: 0->500, 1->100, 2->600, 3->200, 4->700, 5->300, 6->800
  // sorted: 100(1), 200(3), 300(5), 500(0), 600(2), 700(4), 800(6)
  std::vector<std::uint32_t> expected0 = {1, 3, 5, 0, 2, 4, 6};
  BOOST_REQUIRE(result.protoTracks.size() == 2u);
  BOOST_CHECK_EQUAL_COLLECTIONS(result.protoTracks[0].begin(), result.protoTracks[0].end(),
                                expected0.begin(), expected0.end());
  // proto track of particle 2: beamX 10->550, 11->110, 12->660, 13->220, 14->770, 15->330, 16->880
  // sorted: 110(11), 220(13), 330(15), 550(10), 660(12), 770(14), 880(16)
  std::vector<std::uint32_t> expected2 = {11, 13, 15, 10, 12, 14, 16};
  BOOST_CHECK_EQUAL_COLLECTIONS(result.protoTracks[1].begin(), result.protoTracks[1].end(),
                                expected2.begin(), expected2.end());
  BOOST_TEST(result.origins[0] == 0u);
  BOOST_TEST(result.origins[1] == 2u);
  BOOST_TEST(stats.nMeasurementsUsed == 14u);  // 7 + 7

  // out-of-range barcodes and measurement indices are ignored
  input.particleMeasurements.emplace_back(99, 0);   // no particle 99
  input.particleMeasurements.emplace_back(1, 99);   // no measurement 99
  auto again = makeTruthProtoTracks(input, cfg, gctx, mctx, 42);
  BOOST_TEST(again.protoTracks.size() == 2u);
}

// ---- smearing and seed covariance ------------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(smearing_and_covariance) {
  TruthSeedingInput input;
  TruthSeedParticle p;
  p.position = Acts::Vector3(-1.1, 1., 0.5);
  p.momentum = Acts::Vector3(2.5, 0.1, 0.05);
  p.charge = -1.;
  p.time = 3.;
  input.particles = {p};
  input.measurementBeamX = std::vector<double>(8, 100.);
  for (std::uint32_t m = 0; m < 8; ++m) {
    input.particleMeasurements.emplace_back(1, m);
  }
  TruthSeedingConfig cfg;
  cfg.minHits = 6;
  cfg.beamSpot = p.position;  // vertex == beam spot: exact direct truth

  // no smearing: parameters are the exact truth, covariance the configured diagonal
  TruthSeedingConfig exact = cfg;
  exact.sigmaD0 = exact.sigmaZ0 = exact.sigmaPhi = exact.sigmaTheta = exact.sigmaRelP = 0.;
  exact.covInflation = 10.;
  exact.sigmaTime = 1000.;
  auto truth = makeTruthProtoTracks(input, exact, gctx, mctx, 1);
  BOOST_REQUIRE(truth.protoTracks.size() == 1u);
  const Acts::BoundVector b = truth.initialParameters[0].parameters();
  HPSACTS_CHECK_ABS(b[Acts::eBoundLoc0], 0., 1e-12);
  HPSACTS_CHECK_ABS(b[Acts::eBoundLoc1], 0., 1e-12);
  HPSACTS_CHECK_ABS(b[Acts::eBoundPhi], std::atan2(0.1, 2.5), 1e-12);
  HPSACTS_CHECK_ABS(b[Acts::eBoundTheta], std::acos(0.05 / p.momentum.norm()), 1e-12);
  HPSACTS_CHECK_ABS(b[Acts::eBoundQOverP], -1. / p.momentum.norm(), 1e-12);
  HPSACTS_CHECK_ABS(b[Acts::eBoundTime], 3., 1e-12);
  // with all sigmas 0 the covariance diagonal is 0 too (0 smeared); the time variance stays
  const auto& cov = *truth.initialParameters[0].covariance();
  HPSACTS_CHECK_ABS(cov(Acts::eBoundTime, Acts::eBoundTime), 1e6, 1e-6);
  BOOST_TEST(truth.initialParameters[0].particleHypothesis().absolutePdg() ==
             Acts::ParticleHypothesis::muon().absolutePdg());

  // default-ish smearing: reproducible for the same seed, parameters within wide bounds
  TruthSeedingConfig smeared = cfg;
  smeared.sigmaD0 = 0.5;
  smeared.sigmaZ0 = 0.5;
  smeared.sigmaPhi = 5e-3;
  smeared.sigmaTheta = 5e-3;
  smeared.sigmaRelP = 0.05;
  smeared.covInflation = 10.;
  auto a = makeTruthProtoTracks(input, smeared, gctx, mctx, 123);
  auto b2 = makeTruthProtoTracks(input, smeared, gctx, mctx, 123);
  auto c = makeTruthProtoTracks(input, smeared, gctx, mctx, 124);
  BOOST_TEST((a.initialParameters[0].parameters() - b2.initialParameters[0].parameters()).isZero());
  BOOST_TEST(!(a.initialParameters[0].parameters() - c.initialParameters[0].parameters()).isZero());
  const Acts::BoundVector& s = a.initialParameters[0].parameters();
  BOOST_TEST(std::abs(s[Acts::eBoundLoc0]) < 6. * smeared.sigmaD0);
  BOOST_TEST(std::abs(s[Acts::eBoundQOverP] / b[Acts::eBoundQOverP] - 1.) < 6. * smeared.sigmaRelP);

  // seed covariance = (inflation * sigma)^2, q/p relative to |q/p|, time sigmaTime^2
  const auto& sc = *a.initialParameters[0].covariance();
  HPSACTS_CHECK_ABS(sc(Acts::eBoundLoc0, Acts::eBoundLoc0), std::pow(10. * 0.5, 2), 1e-9);
  HPSACTS_CHECK_ABS(sc(Acts::eBoundLoc1, Acts::eBoundLoc1), std::pow(10. * 0.5, 2), 1e-9);
  HPSACTS_CHECK_ABS(sc(Acts::eBoundPhi, Acts::eBoundPhi), std::pow(10. * 5e-3, 2), 1e-12);
  HPSACTS_CHECK_ABS(sc(Acts::eBoundTheta, Acts::eBoundTheta), std::pow(10. * 5e-3, 2), 1e-12);
  const double qopExp = 10. * 0.05 * std::abs(s[Acts::eBoundQOverP]);
  HPSACTS_CHECK_ABS(sc(Acts::eBoundQOverP, Acts::eBoundQOverP), qopExp * qopExp, 1e-12);
  HPSACTS_CHECK_ABS(sc(Acts::eBoundTime, Acts::eBoundTime), 1e6, 1e-6);
  // off-diagonal zero
  HPSACTS_CHECK_ABS(sc(Acts::eBoundLoc0, Acts::eBoundPhi), 0., 1e-18);
}
