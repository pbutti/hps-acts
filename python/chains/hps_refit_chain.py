#!/usr/bin/env python3
"""Skeleton of the HPS Java-track refit chain (sequencer plan, section 3b):

    HpsLcioReader -> HpsMeasurementMaker -> HpsLcioCheckAlgorithm

This first skeleton covers everything up to the fit: the tracking geometry built from the hps-java
exporter JSON (tracking frame), the reader decoding the slcio, and the hit-to-surface attachment
(clusters -> 1D eBoundLoc0 measurements on the ACTS sensor surfaces, plus truth maps and the
cluster -> measurement index map). The fitter (HpsJavaTrackProtoMaker -> TrackFittingAlgorithm)
is the next step.

Usage:
    hps_refit_chain.py --input FILE.slcio --geometry DET_geometry.json
        [--events N] [--fieldmap MAP.dat] [--log-every N]

Checks (whole file): the reader totals (4816 events / 57332 clusters / 4430 tracks / 53611 track
hits), every cluster attached (0 dropped, 0 flagged, max |w| < 1e-9 mm). `--fieldmap` is accepted
(and validated on the plateau) so the fit step has its place, but is not used yet.

Prints "HPSACTS_SKIP" and exits 0 when an input file is missing (CTest data-test pattern).
Prints "HPS REFIT CHAIN SKELETON PASSED" on success.
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lcio_reader import check, make_reader_chain  # noqa: E402

import acts  # noqa: E402
import acts.examples  # noqa: E402
import hpsacts  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="hps-java recon slcio (patched LCIO reads it directly)")
    ap.add_argument("--geometry", required=True, help="SVT geometry JSON of the same detector (hps-java exporter)")
    ap.add_argument("--fieldmap", help="HPS field map .dat (validated on the plateau; unused until the fit)")
    ap.add_argument("--events", type=int, default=0, help="process only the first N events (0: all)")
    ap.add_argument("--log-every", type=int, default=0, help="reader progress every N events")
    args = ap.parse_args()

    missing = [p for p in (args.input, args.geometry) if not os.path.exists(p)]
    if missing:
        print(f"HPSACTS_SKIP {' and '.join(missing)} does not exist")
        return 0

    # --- tracking geometry (tracking frame by default; the mapper rotates the clusters) --------
    geo = hpsacts.buildTrackingGeometry(args.geometry, hpsacts.BuildOptions(frame=hpsacts.Frame.Tracking),
                                         acts.logging.WARNING)
    check(geo.frame == hpsacts.Frame.Tracking, "geometry not in the tracking frame")
    check(len(geo) == 40, f"geometry has {len(geo)} sensors, expected 40")

    # --- field (optional in the skeleton; the fit will need it) --------------------------------
    if args.fieldmap and os.path.exists(args.fieldmap):
        field = hpsacts.loadFieldMap(hpsacts.FieldMapConfig(args.fieldmap, frame=hpsacts.Frame.Tracking))
        u = acts.UnitConstants
        cache = field.makeCache(acts.MagneticFieldContext())
        b = field.getField(acts.Vector3(450.0, 0.0, 0.0), cache)
        bz = b[2] / u.T
        print(f"field: B_z on the plateau (x_trk = 450 mm) = {bz:.4f} T")
        check(-0.90 < bz < -0.80, f"plateau B_z = {bz} T, expected ~ -0.85 T")
    else:
        print(f"field map {args.fieldmap} not given or not found: field checks SKIPPED")

    # --- the chain ------------------------------------------------------------------------------
    reader, check_alg = make_reader_chain(args.input, events=args.events, log_every=args.log_every)

    maker_cfg = hpsacts.HpsMeasurementMaker.Config()
    maker_cfg.geometry = geo
    maker_cfg.expectedDropped = 0   # the v10-dev numbers: every cluster attaches
    maker_cfg.expectedFlagged = 0  # and no cluster is off-plane or outside bounds
    maker = hpsacts.HpsMeasurementMaker(maker_cfg, acts.logging.INFO)
    check(isinstance(maker, acts.examples.IAlgorithm), "HpsMeasurementMaker is not an acts.examples.IAlgorithm")

    seq = acts.examples.Sequencer(events=(args.events if args.events > 0 else None),
                                  numThreads=1, logLevel=acts.logging.INFO)
    seq.addReader(reader)
    seq.addAlgorithm(check_alg)
    seq.addAlgorithm(maker)
    # TODO(next step): HpsJavaTrackProtoMaker -> TrackFittingAlgorithm -> HpsFitComparisonWriter
    seq.run()

    full_file = args.events <= 0
    print(f"refit chain skeleton: {check_alg.nEvents} events, {check_alg.nClusters} clusters -> "
          f"{maker.nMeasurements} measurements ({maker.nDropped} dropped, {maker.nFlagged} flagged), "
          f"max |w| {maker.maxAbsW:.3e} mm, {check_alg.nTracks} Java tracks "
          f"({check_alg.nTrackHits} hits)")
    check(check_alg.nTrackHitsUnmapped == 0, f"{check_alg.nTrackHitsUnmapped} track hits are not on a cluster")
    check(maker.nMeasurements == check_alg.nClusters,
          f"{maker.nMeasurements} measurements for {check_alg.nClusters} clusters")
    check(maker.maxAbsW < 1e-9, f"max |w| = {maker.maxAbsW:.3e} mm, expected ~ 1e-13")
    if full_file:
        check(maker.nMeasurements == 57332, f"expected 57332 measurements, got {maker.nMeasurements}")

    if not full_file:
        print("note: whole-file total checks skipped (--events given)")

    if _n_fail() == 0:
        print("HPS REFIT CHAIN SKELETON PASSED")
        return 0
    print(f"{_n_fail()} CHECKS FAILED", file=sys.stderr)
    return 1


def _n_fail():
    import lcio_reader
    return lcio_reader.n_fail


if __name__ == "__main__":
    sys.exit(main())
