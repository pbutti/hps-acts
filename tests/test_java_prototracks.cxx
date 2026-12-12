// HpsJavaProtoTracks (java proto tracks + java/truth-smeared seeds, sequencer plan section 3b,
// Component 4 `java` source, config design 2026-12-12), unit tests. All synthetic, no files:
//   1. java TrackState seed at AtPerigee: the initial parameters equal lcioToActs of the same
//      state (pivot = beam spot, bz = -bLocal), the 5x5 covariance is scaled by
//      covInflation^2, the time variance is left as configured, the surface is the perigee
//   2. truth-smeared seed: identical to the truth source's smearing for the same (particle,
//      seed, perigee): the same draws, the same covariance
//   3. hit mapping: the track's own cluster list through the cluster -> measurement map,
//      unmapped hits/clusters skipped and counted, below-minHits tracks skipped, sorting
//      along the beam coordinate, duplicates counted and kept, origins = java track index
//   4. java-seed skips: no AtPerigee state, bLocal <= 0, pivot != beam spot (stats only)
#define BOOST_TEST_MODULE HpsJavaProtoTracks
#include "TestUtils.h"

#include "hpsacts/HpsJavaProtoTracks.h"
#include "hpsacts/HpsTruthProtoTracks.h"

#include <Acts/Surfaces/PerigeeSurface.hpp>

#include <random>
#include <stdexcept>

using namespace hpsacts;
namespace u = Acts::UnitConstants;

namespace {

const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
const Acts::MagneticFieldContext mctx;

const Acts::Vector3 kBeamSpot = Acts::Vector3(-1.1, 0., 0.);

/// A diagonal LCIO cov15 (sigma = value per parameter).
std::array<double, 15> diagCov15(double d0, double phi, double omega, double z0, double tanL) {
  const double s[5] = {d0, phi, omega, z0, tanL};
  std::array<double, 15> cov{};
  int k = 0;
  for (int r = 0; r < 5; ++r) {
    for (int c = 0; c <= r; ++c) {
      cov[k++] = (r == c) ? s[r] * s[r] : 0.;
    }
  }
  return cov;
}

/// A java track with an AtPerigee state carrying the given helix/cov/bLocal.
JavaSeedTrack javaTrack(std::vector<std::int32_t> clusters, LcioHelix helix, double bLocal) {
  JavaSeedTrack t;
  t.clusterIndices = std::move(clusters);
  JavaPerigeeState state;
  const auto hv = helixVector(helix);
  for (int i = 0; i < 5; ++i) {
    state.params[i] = hv[i];
  }
  state.cov = helix.cov;
  state.referencePoint = {kBeamSpot.x(), kBeamSpot.y(), kBeamSpot.z()};
  state.bLocal = bLocal;
  t.perigee = std::move(state);
  return t;
}

JavaSeedingConfig javaConfig(JavaSeedParameters parameters, double covInflation = 10.) {
  JavaSeedingConfig c;
  c.parameters = parameters;
  c.minHits = 6;
  c.beamSpot = kBeamSpot;
  c.covInflation = covInflation;
  return c;
}

/// The muon-sample-like helix of the conversion tests: d0 0.5 mm, phi0 0.1, omega 2e-3 /mm,
/// z0 0.2 mm, tanL 0.05, at |B| = 0.6979 T (the AtPerigee bLocal of the v10-dev file).
LcioHelix sampleHelix() {
  LcioHelix h;
  h.d0 = 0.5;
  h.phi0 = 0.1;
  h.omega = 2e-3;
  h.z0 = 0.2;
  h.tanLambda = 0.05;
  h.cov = diagCov15(0.1, 5e-3, 1e-4, 0.1, 1e-3);
  return h;
}

}  // namespace

// ---- 1. the java TrackState seed at AtPerigee --------------------------------------------------------------
BOOST_AUTO_TEST_CASE(java_state_seed_at_perigee) {
  const double bLocal = 0.6979;

  JavaSeedingInput input;
  input.tracks.push_back(javaTrack({0, 1, 2, 3, 4, 5, 6, 7}, sampleHelix(), bLocal));
  input.clusterToMeasurement = {0, 1, 2, 3, 4, 5, 6, 7};
  input.measurementBeamX = {10, 20, 30, 40, 50, 60, 70, 80};

  const double inflation = 3.;
  auto config = javaConfig(JavaSeedParameters::Java, inflation);

  JavaSeedingStats stats;
  const auto out = makeJavaProtoTracks(input, config, gctx, mctx, 42, &stats);

  BOOST_TEST(out.protoTracks.size() == 1u);
  BOOST_TEST(out.origins.size() == 1u);
  BOOST_TEST(out.origins[0] == 0u);
  BOOST_TEST(out.protoTracks[0] == (std::vector<std::uint32_t>{0, 1, 2, 3, 4, 5, 6, 7}),
             boost::test_tools::per_element());
  BOOST_TEST(stats.nProtoTracks == 1u);
  BOOST_TEST(stats.nJavaSeeds == 1u);
  BOOST_TEST(stats.nTruthSeeds == 0u);
  BOOST_TEST(stats.nUnmappedHits == 0u);
  BOOST_TEST(stats.nUnmappedClusters == 0u);
  BOOST_TEST(stats.nMeasurementsUsed == 8u);

  // the seed is lcioToActs of the same state: same parameters, same perigee, muon hypothesis
  LcioToActsConfig refCfg;
  refCfg.particleHypothesis = Acts::ParticleHypothesis::muon();
  const auto reference = lcioToActs(sampleHelix(), kBeamSpot, -bLocal * Acts::UnitConstants::T, refCfg);
  const auto& seed = out.initialParameters[0];
  for (int i = 0; i < 6; ++i) {
    HPSACTS_CHECK_ABS(seed.parameters()[i], reference.parameters()[i], 1e-12);
  }
  HPSACTS_CHECK_ABS(seed.referenceSurface().center(gctx).x(), kBeamSpot.x(), 1e-12);
  HPSACTS_CHECK_ABS(seed.referenceSurface().center(gctx).y(), kBeamSpot.y(), 1e-12);
  HPSACTS_CHECK_ABS(seed.referenceSurface().center(gctx).z(), kBeamSpot.z(), 1e-12);
  BOOST_TEST(seed.particleHypothesis().absolutePdg() ==
              Acts::ParticleHypothesis::muon().absolutePdg());

  // the 5x5 parameter covariance is the converted Java covariance x inflation^2; the time
  // variance is left as configured
  const auto refCov = reference.covariance().value();
  const auto cov = seed.covariance().value();
  for (int r = 0; r < 5; ++r) {
    for (int c = 0; c < 5; ++c) {
      HPSACTS_CHECK_ABS(cov(r, c), inflation * inflation * refCov(r, c), 1e-12);
    }
  }
  HPSACTS_CHECK_ABS(cov(Acts::eBoundTime, Acts::eBoundTime),
                    config.timeVariance, 1e-12);
}

// ---- 2. the truth-smeared seed equals the truth source's smearing ------------------------------------------
BOOST_AUTO_TEST_CASE(truth_smeared_seed_matches_truth_source) {
  // a muon at the beam spot, momentum along +x (on the perigee plane: direct transform)
  TruthSeedParticle particle;
  particle.position = kBeamSpot;
  particle.momentum = Acts::Vector3(2., 0., 0.1).normalized() * 2.5;
  particle.charge = -1.;
  particle.time = 0.;

  JavaSeedingInput input;
  JavaSeedTrack track;
  track.clusterIndices = {0, 1, 2, 3, 4, 5};
  track.matchedParticle = 0;
  input.tracks.push_back(std::move(track));
  input.clusterToMeasurement = {0, 1, 2, 3, 4, 5};
  input.measurementBeamX = {10, 20, 30, 40, 50, 60};
  input.particles.push_back(particle);

  auto config = javaConfig(JavaSeedParameters::TruthSmeared);
  config.truth.sigmaD0 = 0.5;
  config.truth.sigmaZ0 = 0.5;
  config.truth.sigmaPhi = 5e-3;
  config.truth.sigmaTheta = 5e-3;
  config.truth.sigmaRelP = 0.05;
  config.truth.covInflation = 10.;
  config.truth.sigmaTime = 1000.;
  config.truth.hypothesis = Acts::ParticleHypothesis::muon();

  const std::uint64_t eventSeed = 424242;
  JavaSeedingStats stats;
  const auto out = makeJavaProtoTracks(input, config, gctx, mctx, eventSeed, &stats);
  BOOST_TEST(stats.nTruthSeeds == 1u);
  BOOST_TEST(stats.nJavaSeeds == 0u);

  // the reference: the same truth at the perigee, the same rng seeding as the helper
  // (eventSeed + golden * (trackIndex + 1), splitmix64 mix)
  const auto truth = truthParametersAtPerigee(particle, kBeamSpot,
                                              Acts::ParticleHypothesis::muon(), gctx, mctx);
  const auto perigee = Acts::Surface::makeShared<Acts::PerigeeSurface>(kBeamSpot);
  std::uint64_t s = eventSeed + 0x9E3779B97F4A7C15ULL * 1ULL;
  s ^= s >> 30;
  std::mt19937_64 rng(s);
  const auto expected = smearedTruthSeed(truth, config.truth, perigee, rng);

  for (int i = 0; i < 6; ++i) {
    HPSACTS_CHECK_ABS(out.initialParameters[0].parameters()[i], expected.parameters()[i], 1e-15);
  }
  const auto cov = out.initialParameters[0].covariance().value();
  const auto expCov = expected.covariance().value();
  for (int r = 0; r < 6; ++r) {
    for (int c = 0; c < 6; ++c) {
      HPSACTS_CHECK_ABS(cov(r, c), expCov(r, c), 1e-15);
    }
  }

  // a track without a matched particle cannot be truth-seeded: skipped, counted
  JavaSeedTrack noMatch;
  noMatch.clusterIndices = {0, 1, 2, 3, 4, 5};
  noMatch.matchedParticle = -1;
  input.tracks.push_back(std::move(noMatch));
  JavaSeedingStats stats2;
  const auto out2 = makeJavaProtoTracks(input, config, gctx, mctx, eventSeed, &stats2);
  BOOST_TEST(stats2.nTruthSeeds == 1u);
  BOOST_TEST(stats2.nSeedFailures == 1u);
  BOOST_TEST(out2.protoTracks.size() == 1u);
  BOOST_TEST(out2.origins[0] == 0u);  // the second track's origin never appears
}

// ---- 3. hit mapping, sorting, duplicates, below-minHits ----------------------------------------------------
BOOST_AUTO_TEST_CASE(hit_mapping_sorting_and_skips) {
  JavaSeedingInput input;
  // A: 8 hits incl. one that is not a cluster (-1) and one on a dropped cluster (map -1)
  JavaSeedTrack a = javaTrack({0, -1, 2, 3, 4, 5, 6, 7}, sampleHelix(), 0.6979);
  a.matchedParticle = 0;
  // B: 5 hits: below minHits
  JavaSeedTrack b = javaTrack({0, 1, 2, 3, 4}, sampleHelix(), 0.6979);
  // C: a repeated cluster (duplicate measurement, kept and counted)
  JavaSeedTrack c = javaTrack({3, 3, 4, 5, 6, 7, 8, 9}, sampleHelix(), 0.6979);
  input.tracks.push_back(std::move(a));
  input.tracks.push_back(std::move(b));
  input.tracks.push_back(std::move(c));
  // cluster 7 dropped by the maker; measurement 8 has a SMALLER beam coordinate than 3..7,
  // so the sort must reorder
  input.clusterToMeasurement = {0, 1, 2, 3, 4, 5, 6, -1, 7, 8};
  input.measurementBeamX = {50, 10, 40, 70, 80, 60, 30, 20, 90};
  TruthSeedParticle particle;
  particle.position = kBeamSpot;
  particle.momentum = Acts::Vector3(2., 0.5, 0.1).normalized() * 3.;
  particle.charge = -1.;
  input.particles.push_back(particle);

  auto config = javaConfig(JavaSeedParameters::Java);
  config.truth.hypothesis = Acts::ParticleHypothesis::muon();

  JavaSeedingStats stats;
  const auto out = makeJavaProtoTracks(input, config, gctx, mctx, 7, &stats);

  BOOST_TEST(out.protoTracks.size() == 2u);  // A and C
  BOOST_TEST(out.origins == (std::vector<std::uint32_t>{0, 2}), boost::test_tools::per_element());
  // A: cluster 7 dropped -> measurement 7 of track A falls out; indices sorted by beam X:
  // clusters {0,2,3,4,5,6} -> measurements {0,2,3,4,5,6} -> beam X {50,40,70,80,60,30}
  BOOST_TEST(out.protoTracks[0] == (std::vector<std::uint32_t>{6, 2, 0, 5, 3, 4}),
             boost::test_tools::per_element());
  // C: clusters {3,3,4,5,6,7,8,9}: cluster 7 is dropped by the maker, the rest map to
  // measurements {3,3,4,5,6,7,8} -> beam X {70,70,80,60,30,20,90}; sorted along the beam:
  // 20->7, 30->6, 60->5, 70->3, 70->3 (tie, equal indices), 80->4, 90->8
  BOOST_TEST(out.protoTracks[1] == (std::vector<std::uint32_t>{7, 6, 5, 3, 3, 4, 8}),
             boost::test_tools::per_element());
  BOOST_TEST(stats.nTracks == 3u);
  BOOST_TEST(stats.nUnmappedHits == 1u);
  BOOST_TEST(stats.nUnmappedClusters == 2u);
  BOOST_TEST(stats.nBelowMinHits == 1u);
  BOOST_TEST(stats.nDuplicateMeasurements == 1u);
  BOOST_TEST(stats.nProtoTracks == 2u);
  BOOST_TEST(stats.nMeasurementsUsed == 6u + 7u);
}

// ---- 4. java-seed skips: missing perigee, no bLocal, pivot mismatch -----------------------------------------
BOOST_AUTO_TEST_CASE(java_seed_skip_paths) {
  const double bLocal = 0.6979;

  // a fresh, well-mapped input per sub-test (never reused across moves)
  auto makeInput = [&](JavaSeedTrack track) {
    JavaSeedingInput in;
    in.tracks.push_back(std::move(track));
    in.clusterToMeasurement = {0, 1, 2, 3, 4, 5};
    in.measurementBeamX = {10, 20, 30, 40, 50, 60};
    return in;
  };
  auto run = [&](JavaSeedingInput in, JavaSeedingConfig cfg) {
    JavaSeedingStats st;
    auto out = makeJavaProtoTracks(in, cfg, gctx, mctx, 1, &st);
    return std::make_pair(std::move(out), st);
  };

  // no AtPerigee state
  {
    JavaSeedTrack t;
    t.clusterIndices = {0, 1, 2, 3, 4, 5};
    auto [out, st] = run(makeInput(std::move(t)), javaConfig(JavaSeedParameters::Java));
    BOOST_TEST(out.protoTracks.empty());
    BOOST_TEST(st.nMissingPerigee == 1u);
  }
  // bLocal = 0 (a file written without the lcsim 4.5 float)
  {
    auto [out, st] = run(makeInput(javaTrack({0, 1, 2, 3, 4, 5}, sampleHelix(), 0.)),
                         javaConfig(JavaSeedParameters::Java));
    BOOST_TEST(out.protoTracks.empty());
    BOOST_TEST(st.nWithoutBLocal == 1u);
  }
  // the AtPerigee pivot is not the configured beam spot: a java-parameter seed is skipped,
  // but the truth-smeared seed does not care about the perigee state at all
  {
    JavaSeedTrack t = javaTrack({0, 1, 2, 3, 4, 5}, sampleHelix(), bLocal);
    t.perigee->referencePoint = {kBeamSpot.x() + 1e-3, 0., 0.};
    auto [out, st] = run(makeInput(std::move(t)), javaConfig(JavaSeedParameters::Java));
    BOOST_TEST(out.protoTracks.empty());
    BOOST_TEST(st.nPivotMismatches == 1u);

    TruthSeedParticle particle;
    particle.position = kBeamSpot;
    particle.momentum = Acts::Vector3(2., 0.5, 0.1).normalized() * 3.;
    particle.charge = -1.;
    JavaSeedTrack t2 = javaTrack({0, 1, 2, 3, 4, 5}, sampleHelix(), bLocal);
    t2.perigee->referencePoint = {kBeamSpot.x() + 1e-3, 0., 0.};  // still mismatched
    t2.matchedParticle = 0;
    auto in = makeInput(std::move(t2));
    in.particles.push_back(particle);
    auto cfg = javaConfig(JavaSeedParameters::TruthSmeared);
    cfg.truth.hypothesis = Acts::ParticleHypothesis::muon();
    auto [out2, st2] = run(std::move(in), cfg);
    BOOST_TEST(out2.protoTracks.size() == 1u);
    BOOST_TEST(st2.nTruthSeeds == 1u);
    BOOST_TEST(st2.nPivotMismatches == 0u);  // the perigee state is never looked at
  }
}
