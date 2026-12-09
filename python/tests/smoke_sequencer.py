#!/usr/bin/env python3
"""Smoke test of the hpsacts Python module (CTest: python_smoke_sequencer, label "python").

1. import acts, acts.examples, hpsacts;
2. build the tracking geometry (tracking frame) and check the number of sensitive surfaces against the JSON and
   against the C++ geometry_check; check the sensor lookups;
3. load the field map (skipped if missing) and check B_z on the plateau in the tracking frame (~ -0.85 T);
4. check type sharing with ACTS: the geometry and field are accepted by acts.examples.makeKalmanFitterFunction;
5. run an acts.examples.Sequencer for N events with only HpsEventCounterAlgorithm and check the count.

Prints "SMOKE TEST PASSED" on success; every failed check prints "FAIL: ...".
"""

import argparse
import json
import math
import os
import re
import subprocess
import sys

n_fail = 0


def check(ok, what):
    global n_fail
    if not ok:
        n_fail += 1
        print(f"FAIL: {what}", flush=True)
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--geometry", required=True, help="SVT geometry JSON (hps-java exporter)")
    ap.add_argument("--fieldmap", help="HPS field map .dat (field checks are skipped if missing)")
    ap.add_argument("--geometry-check", help="geometry_check executable, for the C++ sensitive-surface count")
    ap.add_argument("--events", type=int, default=25)
    args = ap.parse_args()

    # 1. imports
    import acts
    import acts.examples
    import hpsacts

    v = acts.version
    print(f"acts {v.major}.{v.minor}.{v.patch} from {os.path.dirname(acts.__file__)}")
    print(f"hpsacts from {os.path.dirname(hpsacts.__file__)}")
    u = acts.UnitConstants

    # 2. geometry
    opts = hpsacts.BuildOptions(frame=hpsacts.Frame.Tracking)
    check(opts.envelopeBeam == 5.0, f"BuildOptions default envelopeBeam {opts.envelopeBeam}")
    geo = hpsacts.buildTrackingGeometry(args.geometry, opts, acts.logging.WARNING)
    tg = geo.trackingGeometry
    check(isinstance(tg, acts.TrackingGeometry), f"trackingGeometry is {type(tg)}, not acts.TrackingGeometry")
    check(geo.frame == hpsacts.Frame.Tracking, "geometry not in the tracking frame")

    sensitive = []
    tg.visitSurfaces(lambda s: sensitive.append(s.geometryId), True)
    n_sens = len(sensitive)
    with open(args.geometry) as f:
        n_json = len(json.load(f)["sensors"])
    print(f"geometry {geo.detector}: {n_sens} sensitive surfaces (acts visitSurfaces), {n_json} sensors in the "
          f"JSON, {len(geo)} HpsSensors")
    check(n_sens == n_json == len(geo), f"sensitive surfaces {n_sens}, JSON sensors {n_json}, HpsSensors {len(geo)}")

    if args.geometry_check:
        out = subprocess.run([args.geometry_check, args.geometry, "10"], capture_output=True, text=True).stdout
        m = re.search(r"structure: (\d+) sensitive surfaces", out)
        if check(m is not None, "geometry_check output has no 'structure: N sensitive surfaces' line"):
            print(f"geometry_check (C++): {m.group(1)} sensitive surfaces")
            check(int(m.group(1)) == n_sens, f"C++ geometry_check counts {m.group(1)}, Python {n_sens}")

    # lookups: every sensor is found back by its sensor id and its geometry id
    for s in geo.sensors:
        check(geo.findBySensorId(s.sensorId).name == s.name, f"findBySensorId({s.sensorId})")
        check(geo.findByGeometryId(s.geometryId).name == s.name, f"findByGeometryId({s.geometryId})")
        check(geo.findByGeometryId(s.geometryId.value).name == s.name, f"findByGeometryId(int {s.geometryId})")
        check(s.surface.geometryId == s.geometryId, f"{s.name}: surface geometry id")
    check(geo.findBySensorId(-12345) is None, "findBySensorId(unknown) is not None")
    check(sorted(sensitive, key=lambda g: g.value) == sorted((s.geometryId for s in geo.sensors), key=lambda g: g.value),
          "geometry ids of the sensors differ from the sensitive surfaces of the tracking geometry")
    print(f"lookups: {len(geo)} sensors found by sensor id and geometry id; e.g. {geo.sensors[0]}")

    # the acts.TrackingGeometry keeps the HPS sensors (the surface placements) alive on its own: drop the
    # HpsTrackingGeometry, build a few more objects, then the surface centres must still be those of geo
    gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
    tg_only = hpsacts.buildTrackingGeometry(args.geometry).trackingGeometry
    _ = [hpsacts.buildTrackingGeometry(args.geometry) for _ in range(2)]
    centres = {}
    tg_only.visitSurfaces(lambda s: centres.__setitem__(s.geometryId.value, s.center(gctx)), True)
    max_d = max(max(abs(centres[s.geometryId.value][i] - s.surface.center(gctx)[i]) for i in range(3))
                for s in geo.sensors)
    check(len(centres) == n_json and max_d < 1e-9,
          f"trackingGeometry alone (HpsTrackingGeometry dropped): {len(centres)} surfaces, max |d centre| {max_d}")

    # 3. field
    field = None
    if args.fieldmap and os.path.exists(args.fieldmap):
        field = hpsacts.loadFieldMap(hpsacts.FieldMapConfig(args.fieldmap, frame=hpsacts.Frame.Tracking))
        check(isinstance(field, acts.MagneticFieldProvider), f"field is {type(field)}, not acts.MagneticFieldProvider")
        cache = field.makeCache(acts.MagneticFieldContext())
        # plateau on the beam line, x_trk = z_det = 300..600 mm (apps/field_check.cxx); take the middle
        b = field.getField(acts.Vector3(450.0, 0.0, 0.0), cache)
        bx, by, bz = (b[i] / u.T for i in range(3))
        print(f"field {type(field).__name__}: B(x_trk=450 mm, 0, 0) = ({bx:.5f}, {by:.5f}, {bz:.5f}) T")
        check(-0.90 < bz < -0.80, f"plateau B_z = {bz} T, expected ~ -0.85 T")
        check(math.hypot(bx, by) < 0.01, f"plateau |B_x, B_y| = {math.hypot(bx, by)} T")
    else:
        print(f"field map {args.fieldmap} not found: field checks SKIPPED")

    # 4. type sharing with acts.examples: the stock fitter accepts our geometry and field
    kf_field = field if field is not None else acts.ConstantBField(acts.Vector3(0, 0, -0.85 * u.T))
    fit = acts.examples.makeKalmanFitterFunction(
        tg, kf_field, multipleScattering=True, energyLoss=True, reverseFilteringMomThreshold=0.0,
        reverseFilteringCovarianceScaling=1.0, freeToBoundCorrection=acts.examples.FreeToBoundCorrection(False),
        chi2Cut=float("inf"), useJosephFormulation=False, level=acts.logging.WARNING)
    check(fit is not None, "makeKalmanFitterFunction(hps geometry, hps field) returned None")
    print(f"acts.examples.makeKalmanFitterFunction accepted the HPS geometry and "
          f"{'HPS field' if field is not None else 'a constant field'}: {type(fit).__name__}")

    # 5. Sequencer with the trivial algorithm
    n = args.events
    alg = hpsacts.HpsEventCounterAlgorithm(
        config=hpsacts.HpsEventCounterAlgorithm.Config(), level=acts.logging.INFO)
    check(alg.config.logEvery == 0 and alg.config.expectedEvents == 0, "Config defaults")
    cfg = hpsacts.HpsEventCounterAlgorithm.Config()
    cfg.logEvery = 10
    cfg.expectedEvents = n  # C++ finalize() aborts on a mismatch
    alg = hpsacts.HpsEventCounterAlgorithm(cfg, acts.logging.INFO)
    check(isinstance(alg, acts.examples.IAlgorithm), "HpsEventCounterAlgorithm is not an acts.examples.IAlgorithm")
    seq = acts.examples.Sequencer(events=n, numThreads=1, logLevel=acts.logging.INFO)
    seq.addAlgorithm(alg)
    seq.run()
    print(f"Sequencer: {alg.nEvents} events counted (requested {n}), sum of event numbers {alg.eventNumberSum}")
    check(alg.nEvents == n, f"counted {alg.nEvents} events, expected {n}")
    check(alg.eventNumberSum == n * (n - 1) // 2, f"sum of event numbers {alg.eventNumberSum}, expected {n*(n-1)//2}")

    print("SMOKE TEST PASSED" if n_fail == 0 else f"{n_fail} CHECKS FAILED")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
