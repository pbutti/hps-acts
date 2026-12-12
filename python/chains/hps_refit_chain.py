#!/usr/bin/env python3
"""The HPS refit chain (sequencer plan, section 3b): the first ACTS fit of hps-java clusters.

    HpsLcioReader -> HpsMeasurementMaker -> HpsProtoTrackCreator (source: truth | java)
        -> stock TrackFittingAlgorithm (ACTS Kalman) -> TrackTruthMatcher
        -> HpsRefitCheckAlgorithm (printed validation) + PythonTrackParameterPerformanceWriter

Milestone 1 of the plan (source truth): refit the hps-java strip clusters with the ACTS Kalman
fitter, seeded from smeared MC truth, and validate geometry, field, material and the parameter
conventions via truth (chi2/ndf ~ 1, pulls ~ N(0,1)) and against the hps-java KalmanFullTracks
reference. The java source (sequencer plan section 3b, 2026-12-12) refits the tracks hps-java
ACTUALLY produces, with exactly Java's own hit content; the initial parameters are configurable
(--initial-params java: the track's AtPerigee TrackState, covariance x --java-cov-inflation^2;
--initial-params truth: the matched particle's truth, smeared like the truth source). The start
location is the AtPerigee state only (decided 2026-12-12: AtFirstHit is not needed). Proto track creation is a separate algorithm (HpsProtoTrackCreator) so the stock fitter stays
untouched and both sources reuse the same refit chain.

Usage:
    hps_refit_chain.py --input FILE.slcio --geometry DET_geometry.json
        [--fieldmap MAP.dat] [--events N] [--source {truth,java}] [--min-hits N]
        [--initial-params {java,truth}] [--java-cov-inflation F]
        [--beam-spot X,Y,Z] [--sigma-d0 MM] [--sigma-z0 MM] [--sigma-phi RAD] [--sigma-theta RAD]
        [--sigma-rel-p FRACTION] [--cov-inflation F] [--seed N] [--no-multiple-scattering]
        [--energy-loss] [--fitter-debug] [--monitoring OUT.root] [--no-monitoring]

The field map is REQUIRED for the fit: --fieldmap, else the hps-acts default
data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat, else the chain fails with a
clear message. The beam spot (tracking frame) is the AtPerigee TrackState reference point of the
hps-java file (the Kalman beam spot), read with hpsacts.readKalmanBeamSpot; --beam-spot overrides
it. HpsProtoTrackCreator asserts the constancy of every AtPerigee reference point during the run
(abort on mismatch by construction; the seeding perigee and the fitter's reference surface are the
same perigee at the beam spot, so ACTS and Java parameters compare directly).

Checks (whole file unless --events): the reader totals (4816 events / 57332 clusters / 4430
tracks / 53611 track hits), every cluster attached (0 dropped, 0 flagged, max |w| < 1e-9 mm),
one initial parameter set per proto track, and the expected proto/fitted-track numbers
(--expected-proto-tracks, --expected-fitted-tracks, ...; 0 = no check).

Prints "HPSACTS_SKIP" and exits 0 when an input file is missing (CTest data-test pattern).
Prints "HPS REFIT CHAIN PASSED" on success.
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lcio_reader import check, make_reader_chain  # noqa: E402

import acts  # noqa: E402
import acts.examples  # noqa: E402
import hpsacts  # noqa: E402

DEFAULT_FIELDMAP = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "data", "fieldmaps",
    "334acm3_8kg_corrected_unfolded_scaled_1.06172.dat")


def make_fit_function():
    """A Python Gaussian-fit backend for the stock performance writer: moments of the bins in the
    fit range. Returns (mean, std, 0, 0), or None if the histogram cannot be read."""
    try:
        import numpy as np
    except ImportError:
        return lambda hist, fit_range: None

    def fit(hist, fit_range):
        try:
            h = hist.histogram
            values = np.asarray(h.values(), dtype=float)
            centers = np.asarray(h.axes[0].centers(), dtype=float)
        except Exception:
            return None
        if fit_range is not None:
            lo, hi = fit_range
            mask = (centers >= lo) & (centers <= hi)
            values, centers = values[mask], centers[mask]
        total = values.sum()
        if total <= 0:
            return None
        mean = float((values * centers).sum() / total)
        var = float((values * (centers - mean) ** 2).sum() / total)
        return (mean, var ** 0.5, 0.0, 0.0)

    return fit


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="hps-java recon slcio (patched LCIO reads it directly)")
    ap.add_argument("--geometry", required=True, help="SVT geometry JSON of the same detector (hps-java exporter)")
    ap.add_argument("--fieldmap", help=f"HPS field map .dat (default: {DEFAULT_FIELDMAP})")
    ap.add_argument("--source", choices=["truth", "java"], default="truth",
                    help="proto-track source: 'truth' = one proto track per MCParticle; "
                         "'java' = one per hps-java KalmanFullTracks track, with exactly "
                         "Java's own hit content")
    ap.add_argument("--initial-params", choices=["truth", "java"], default="java",
                    help="java source only: initial parameters from the track's own "
                         "AtPerigee TrackState ('java') or the truth of the matched "
                         "particle, smeared like the truth source ('truth')")
    ap.add_argument("--java-cov-inflation", type=float, default=10.0,
                    help="java TrackState seeds: 5x5 parameter covariance scale "
                         "(cov * inflation^2)")
    ap.add_argument("--events", type=int, default=0, help="process only the first N events (0: all)")
    ap.add_argument("--log-every", type=int, default=0, help="reader progress every N events")
    # beam spot and seeding
    ap.add_argument("--beam-spot", help="x,y,z [mm], tracking frame; default: the AtPerigee "
                                       "TrackState reference point from the file (Kalman beam spot)")
    ap.add_argument("--min-hits", type=int, default=6, help="measurements per truth proto track")
    ap.add_argument("--sigma-d0", type=float, default=0.5, help="truth smearing sigma_d0 [mm]")
    ap.add_argument("--sigma-z0", type=float, default=0.5, help="truth smearing sigma_z0 [mm]")
    ap.add_argument("--sigma-phi", type=float, default=5e-3, help="truth smearing sigma_phi [rad]")
    ap.add_argument("--sigma-theta", type=float, default=5e-3, help="truth smearing sigma_theta [rad]")
    ap.add_argument("--sigma-rel-p", type=float, default=0.05,
                    help="truth smearing, fractional momentum")
    ap.add_argument("--cov-inflation", type=float, default=10.0,
                    help="seed covariance = (inflation * sigma)^2 per parameter")
    ap.add_argument("--seed", type=int, default=20261210, help="base of the smearing random seed")
    # fitter
    ap.add_argument("--no-multiple-scattering", action="store_true",
                    help="turn multiple scattering off (default: on, like the HPS Kalman)")
    ap.add_argument("--energy-loss", action="store_true",
                    help="turn energy loss on (default: off, like the HPS Kalman; muons at "
                         "1-6 GeV lose < 0.1%% over the ~4%% X0 of the SVT)")
    ap.add_argument("--fitter-debug", action="store_true",
                    help="fitter log level DEBUG (prints fit failure reasons)")
    # expected numbers (whole-run checks; 0 = no check)
    ap.add_argument("--expected-proto-tracks", type=int, default=0)
    ap.add_argument("--expected-fitted-tracks", type=int, default=0)
    ap.add_argument("--expected-fit-failures", type=int, default=0)
    ap.add_argument("--expected-java-compared", type=int, default=0)
    ap.add_argument("--expected-seed-failures", type=int, default=1000,
                    help="allow at most N seeding failures: very soft secondaries that cannot be "
                         "propagated to the perigee (18 over the whole muon sample)")
    # monitoring (plan 3b Component 6): HpsFitComparisonWriter, on by default
    ap.add_argument("--monitoring", nargs="?", const="hps_refit_monitoring.root",
                    default="hps_refit_monitoring.root", metavar="OUT.root",
                    help="HpsFitComparisonWriter output ROOT file (default: on, "
                         "hps_refit_monitoring.root in the working directory; the JSON summary "
                         "goes next to it, .root -> .json)")
    ap.add_argument("--no-monitoring", action="store_true",
                    help="run without HpsFitComparisonWriter (no trees, no JSON summary)")
    return ap.parse_args()


def main():
    args = parse_args()

    missing = [p for p in (args.input, args.geometry) if not os.path.exists(p)]
    if missing:
        print(f"HPSACTS_SKIP {' and '.join(missing)} does not exist")
        return 0

    # --- tracking geometry (tracking frame by default; the mapper rotates the clusters) --------
    geo = hpsacts.buildTrackingGeometry(args.geometry, hpsacts.BuildOptions(frame=hpsacts.Frame.Tracking),
                                        acts.logging.WARNING)
    check(geo.frame == hpsacts.Frame.Tracking, "geometry not in the tracking frame")
    check(len(geo) == 40, f"geometry has {len(geo)} sensors, expected 40")

    # --- field: REQUIRED for the fit (constant-B assumptions fail in the HPS dipole) -----------
    fieldmap = args.fieldmap or DEFAULT_FIELDMAP
    if not os.path.exists(fieldmap):
        print(f"ERROR: the fit needs the field map, and {fieldmap} does not exist; pass --fieldmap",
              file=sys.stderr)
        return 1
    field = hpsacts.loadFieldMap(hpsacts.FieldMapConfig(fieldmap, frame=hpsacts.Frame.Tracking))
    u = acts.UnitConstants
    cache = field.makeCache(acts.MagneticFieldContext())
    b = field.getField(acts.Vector3(450.0, 0.0, 0.0), cache)
    bz = b[2] / u.T
    print(f"field: B_z on the plateau (x_trk = 450 mm) = {bz:.4f} T")
    check(-0.90 < bz < -0.80, f"plateau B_z = {bz} T, expected ~ -0.85 T")

    # --- beam spot (tracking frame): from the file, or overridden -----------------------------
    if args.beam_spot:
        beam_spot = acts.Vector3(*[float(v) for v in args.beam_spot.split(",")])
        print(f"beam spot (override): ({beam_spot[0]}, {beam_spot[1]}, {beam_spot[2]}) mm")
    else:
        spot = hpsacts.readKalmanBeamSpot(args.input, maxEvents=200)
        if not spot.found:
            print(f"ERROR: no KalmanFullTracks AtPerigee TrackState in the first {spot.nEvents} "
                  f"events of {args.input}: the Kalman beam spot cannot be taken from the file; "
                  "pass --beam-spot x,y,z [mm]", file=sys.stderr)
            return 1
        beam_spot = spot.position
        print(f"beam spot (AtPerigee reference points, {spot.nTracks} states in {spot.nEvents} "
              f"events checked): ({beam_spot[0]}, {beam_spot[1]}, {beam_spot[2]}) mm")

    # --- the chain ------------------------------------------------------------------------------
    reader, check_alg = make_reader_chain(args.input, events=args.events, log_every=args.log_every)

    maker_cfg = hpsacts.HpsMeasurementMaker.Config()
    maker_cfg.geometry = geo
    maker_cfg.expectedDropped = 0   # the v10-dev numbers: every cluster attaches
    maker_cfg.expectedFlagged = 0  # and no cluster is off-plane or outside bounds
    maker = hpsacts.HpsMeasurementMaker(maker_cfg, acts.logging.INFO)
    check(isinstance(maker, acts.examples.IAlgorithm), "HpsMeasurementMaker is not an acts.examples.IAlgorithm")

    creator_cfg = hpsacts.HpsProtoTrackCreator.Config()
    creator_cfg.source = (hpsacts.ProtoTrackSource.Truth if args.source == "truth"
                          else hpsacts.ProtoTrackSource.Java)
    creator_cfg.geometry = geo
    creator_cfg.field = field
    creator_cfg.beamSpotFromFile = False   # the chain resolved the beam spot above
    creator_cfg.beamSpot = beam_spot       # every AtPerigee point is checked against it
    creator_cfg.minHits = args.min_hits
    creator_cfg.sigmaD0 = args.sigma_d0
    creator_cfg.sigmaZ0 = args.sigma_z0
    creator_cfg.sigmaPhi = args.sigma_phi
    creator_cfg.sigmaTheta = args.sigma_theta
    creator_cfg.sigmaRelP = args.sigma_rel_p
    creator_cfg.covInflation = args.cov_inflation
    creator_cfg.randomSeed = args.seed
    creator_cfg.expectedProtoTracks = args.expected_proto_tracks
    creator_cfg.expectedSeedFailures = args.expected_seed_failures
    if args.source == "java":
        creator_cfg.inputClusterToMeasurement = "hps_cluster_to_measurement"
        creator_cfg.initialParameters = (hpsacts.JavaSeedParameters.TruthSmeared
                                        if args.initial_params == "truth"
                                        else hpsacts.JavaSeedParameters.Java)
        creator_cfg.javaCovInflation = args.java_cov_inflation
    creator = hpsacts.HpsProtoTrackCreator(creator_cfg, acts.logging.INFO)
    check(isinstance(creator, acts.examples.IAlgorithm), "HpsProtoTrackCreator is not an acts.examples.IAlgorithm")

    # --- the stock ACTS Kalman fitter, untouched -------------------------------------------------
    fit = acts.examples.makeKalmanFitterFunction(
        geo.trackingGeometry, field,
        multipleScattering=not args.no_multiple_scattering,
        energyLoss=args.energy_loss,
        reverseFilteringMomThreshold=0.0,                 # no reverse filtering (ACTS examples default)
        reverseFilteringCovarianceScaling=100.0,
        freeToBoundCorrection=acts.examples.FreeToBoundCorrection(False),
        chi2Cut=float("inf"),                             # no outlier rejection: all clusters on the proto track
        useJosephFormulation=False,
        level=acts.logging.INFO)
    fitter_cfg = acts.examples.TrackFittingAlgorithm.Config()
    fitter_cfg.inputMeasurements = "measurements"
    fitter_cfg.inputProtoTracks = "hps_proto_tracks"
    fitter_cfg.inputInitialTrackParameters = "hps_initial_parameters"
    fitter_cfg.outputTracks = "tracks"
    fitter_cfg.pickTrack = -1
    fitter_cfg.fit = fit
    fitter_cfg.calibrator = acts.examples.makePassThroughCalibrator()
    fitter_cfg.linkForward = False
    fitter_cfg.referenceSurface = acts.Surface.createPerigee(beam_spot)
    fitter = acts.examples.TrackFittingAlgorithm(
        fitter_cfg, acts.logging.DEBUG if args.fitter_debug else acts.logging.INFO)

    # truth matching of the fitted tracks, for the stock performance writer
    matcher_cfg = acts.examples.TrackTruthMatcher.Config()
    matcher_cfg.inputTracks = "tracks"
    matcher_cfg.inputParticles = "particles"
    matcher_cfg.inputMeasurementParticlesMap = "measurement_particles_map"
    matcher_cfg.outputTrackParticleMatching = "track_particle_matching"
    matcher_cfg.outputParticleTrackMatching = "particle_track_matching"
    matcher = acts.examples.TrackTruthMatcher(matcher_cfg, acts.logging.INFO)

    # the printed truth/Java validation (chi2/ndf, pulls, Java AtPerigee comparison)
    refit_cfg = hpsacts.HpsRefitCheckAlgorithm.Config()
    refit_cfg.inputTracks = "tracks"
    refit_cfg.beamSpot = beam_spot
    refit_cfg.field = field
    refit_cfg.expectedFittedTracks = args.expected_fitted_tracks
    refit_cfg.expectedFitFailures = args.expected_fit_failures
    refit_cfg.expectedUnmatchedTracks = 0
    refit_check = hpsacts.HpsRefitCheckAlgorithm(refit_cfg, acts.logging.INFO)
    check(isinstance(refit_check, acts.examples.IAlgorithm),
          "HpsRefitCheckAlgorithm is not an acts.examples.IAlgorithm")

    # the standing monitoring (plan 3b Component 6): per-track/per-hit ROOT trees + JSON summary,
    # on by default (--no-monitoring turns it off). Needs the hps-acts ROOT build (HPSACTS_HAVE_ROOT).
    monitor = None
    if args.monitoring is not None and not args.no_monitoring:
        if not hasattr(hpsacts, "HpsFitComparisonWriter"):
            print("ERROR: hpsacts.HpsFitComparisonWriter is missing: hps-acts was built without "
                  "ROOT (HPSACTS_HAVE_ROOT). Rebuild with ROOT on CMAKE_PREFIX_PATH, or pass "
                  "--no-monitoring", file=sys.stderr)
            return 1
        mon_cfg = hpsacts.HpsFitComparisonWriter.Config()
        mon_cfg.geometry = geo
        mon_cfg.beamSpot = beam_spot       # the same perigee as the fitter and the refit check
        mon_cfg.field = field
        mon_cfg.filePath = args.monitoring
        monitor = hpsacts.HpsFitComparisonWriter(mon_cfg, acts.logging.INFO)
        check(isinstance(monitor, acts.examples.IAlgorithm),
              "HpsFitComparisonWriter is not an acts.examples.IAlgorithm")

    # the stock ACTS performance writer (ROOT-free; histograms via PythonTrackFitterPerformanceWriter,
    # the deprecated alias the plan names)
    writer_cfg = acts.examples.PythonTrackParameterPerformanceWriter.Config()
    writer_cfg.inputTracks = "tracks"
    writer_cfg.inputParticles = "particles"
    writer_cfg.inputTrackParticleMatching = "track_particle_matching"
    writer_cfg.filePath = "performance_track_parameters.root"
    writer_cfg.fitFunction = make_fit_function()
    writer = acts.examples.PythonTrackParameterPerformanceWriter(writer_cfg, acts.logging.INFO)

    seq_cfg = acts.examples.Sequencer.Config()
    if args.events > 0:
        seq_cfg.events = args.events  # otherwise unset: process all available events
    seq_cfg.numThreads = 1
    seq_cfg.logLevel = acts.logging.INFO
    # The stock PythonTrackParameterPerformanceWriter's EffPlotTool divides by zero in
    # Acts::LineSurface::globalToLocal for perigee-hugging directions (an ACTS-side issue, seen
    # 82 times over the whole muon sample, all in the writer): the run must not fail on them.
    seq_cfg.failOnUnmaskedFpe = False
    seq = acts.examples.Sequencer(seq_cfg)
    seq.addReader(reader)
    seq.addAlgorithm(check_alg)
    seq.addAlgorithm(maker)
    seq.addAlgorithm(creator)
    seq.addAlgorithm(fitter)
    seq.addAlgorithm(matcher)
    seq.addAlgorithm(refit_check)
    if monitor is not None:
        seq.addAlgorithm(monitor)
    seq.addWriter(writer)
    seq.run()

    # --- summary and checks ---------------------------------------------------------------------
    full_file = args.events <= 0
    proto_desc = (f"{creator.nProtoTracks} truth proto tracks "
                  f"({creator.nEventsWithProto} events with tracks, {creator.nBelowMinHits} "
                  f"particles below min-hits, {creator.nSharedMeasurements} shared measurements)"
                  if args.source == "truth" else
                  f"{creator.nProtoTracks} java proto tracks ({creator.nJavaSeeds} TrackState "
                  f"seeds, {creator.nTruthSeeds} truth-smeared seeds, "
                  f"{creator.nUnmappedHits} hits not on a cluster, "
                  f"{creator.nUnmappedClusters} hits on a dropped cluster)")
    print(f"refit chain: {check_alg.nEvents} events, {check_alg.nClusters} clusters -> "
          f"{maker.nMeasurements} measurements ({maker.nDropped} dropped, {maker.nFlagged} flagged), "
          f"max |w| {maker.maxAbsW:.3e} mm, {proto_desc}, "
          f"{refit_check.nFittedTracks} fitted ({refit_check.nFitFailures} fit failures), "
          f"{refit_check.nJavaCompared} Java comparisons")
    check(check_alg.nTrackHitsUnmapped == 0, f"{check_alg.nTrackHitsUnmapped} track hits are not on a cluster")
    check(maker.nMeasurements == check_alg.nClusters,
          f"{maker.nMeasurements} measurements for {check_alg.nClusters} clusters")
    check(maker.maxAbsW < 1e-9, f"max |w| = {maker.maxAbsW:.3e} mm, expected ~ 1e-13")
    check(creator.nProtoTracks == creator.nInitialParameters,
          "proto tracks and initial parameter sets differ")
    check(creator.nBeamSpotMismatches == 0, f"{creator.nBeamSpotMismatches} beam-spot mismatches")
    check(refit_check.nUnmatchedTracks == 0, f"{refit_check.nUnmatchedTracks} fitted tracks without truth match")
    if args.source == "java":
        # Java's hit content must be preserved exactly: every track hit maps to a cluster,
        # the maker dropped nothing, and the fitted ACTS track carries exactly the Java
        # track's hits (the writer's per-track invariance counter)
        check(creator.nUnmappedHits == 0, f"{creator.nUnmappedHits} java track hits are not on a cluster")
        check(creator.nUnmappedClusters == 0,
              f"{creator.nUnmappedClusters} java track hits are on a dropped cluster")
        check(creator.nDuplicateMeasurements == 0,
              f"{creator.nDuplicateMeasurements} repeated measurement indices in the java hit lists")
        if args.initial_params == "java":  # only TrackState seeds need the AtPerigee state
            check(creator.nMissingPerigee == 0,
                  f"{creator.nMissingPerigee} java tracks without AtPerigee state (seed skipped)")
            check(creator.nPivotMismatches == 0,
                  f"{creator.nPivotMismatches} AtPerigee pivot mismatches")
            check(creator.nWithoutBLocal == 0, f"{creator.nWithoutBLocal} java tracks without bLocal")
        if monitor is not None:
            check(monitor.nHitsMismatchJava == 0,
                  f"{monitor.nHitsMismatchJava} fitted tracks with nHits != javaNdf + 5: "
                  "the refit did not carry exactly the Java track's hit content")
    if args.expected_java_compared:
        check(refit_check.nJavaCompared == args.expected_java_compared,
              f"expected {args.expected_java_compared} Java comparisons, got {refit_check.nJavaCompared}")
    if monitor is not None:
        # the writer counts every track of the output container; the refit check only the ones it
        # could validate (reference surface + truth match). Its exact counts live in the JSON.
        check(monitor.nFittedTracks >= refit_check.nFittedTracks,
              f"monitoring writer saw {monitor.nFittedTracks} fitted tracks, fewer than the "
              f"{refit_check.nFittedTracks} the refit check validated")
        print(f"refit chain: monitoring written to {monitor.summaryPath} "
              f"({monitor.nHits} hit rows)")
    if full_file:
        check(maker.nMeasurements == 57332, f"expected 57332 measurements, got {maker.nMeasurements}")

    if not full_file:
        print("note: whole-file total checks skipped (--events given)")

    import lcio_reader
    if lcio_reader.n_fail == 0:
        print("HPS REFIT CHAIN PASSED")
        return 0
    print(f"{lcio_reader.n_fail} CHECKS FAILED", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
