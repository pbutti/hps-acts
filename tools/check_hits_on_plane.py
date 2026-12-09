#!/usr/bin/env python3
"""Check that reconstructed clusters lie on an exported SVT geometry.

Usage: check_hits_on_plane.py <prefix> [--ref <ref_prefix>] [--min-hits N]

Reads <prefix>_geometry.json and <prefix>_hits.jsonl (SvtGeometryExportDriver output). For every
cluster the sensor-local position is recomputed from the global position and the exported frame,
local = R^T (global - t), with u = measured, v = along strip, w = normal. Java's own "local" is not
used, except to report the agreement.

Reports per sensor:
  1. w of all clusters (mean, rms, max |w|): a cluster on its sensor plane has |w| << thickness;
  2. u vs strip number for single-strip clusters: least-squares fit u = a + b*strip, with the
     residual rms/max. For thick sensors (L5-L14) one expects b = +-pitch and residuals ~ 0. The
     thin L1-L4 sensors have a non-linear strip numbering and are reported separately.
     The strip comes from the cellID, layout system:6,barrel:3,layer:4,module:12,sensor:1,
     side:32:-2,strip:12 (strip = bits 34-45).
With --ref, also compares the geometry with another export of the same sensors: translation
deltas along the reference u, v, w and the small rotation R_ref^T R (angles about the reference
u, v, w), plus the mean w / mean u shift of this file's clusters on the reference planes.
Exit code 1 if any thick-sensor check fails (|w| > 1 um, or u-vs-strip rms > 1 um, or |b| != pitch).
"""
import argparse, json, math, sys
from collections import defaultdict

W_TOL = 1e-3      # mm
U_RMS_TOL = 1e-3  # mm
PITCH_TOL = 1e-6  # mm


def dot(a, b): return sum(x * y for x, y in zip(a, b))
def sub(a, b): return [x - y for x, y in zip(a, b)]


def strip_of(cell_id): return (cell_id >> 34) & 0xFFF


def load(prefix):
    geo = json.load(open(prefix + "_geometry.json"))
    return geo, {(s["layer"], s["module"]): s for s in geo["sensors"]}


def to_local(s, x):
    d = sub(x, s["translation"])
    return [dot(d, s["u"]), dot(d, s["v"]), dot(d, s["w"])]


def stats(xs):
    n = len(xs)
    if n == 0: return 0, float("nan"), float("nan"), float("nan")
    m = sum(xs) / n
    return n, m, math.sqrt(sum((x - m) ** 2 for x in xs) / n), max(abs(x) for x in xs)


def linfit(xs, ys):
    """Least squares y = a + b x. Returns a, b, residual rms, max |residual|."""
    n = len(xs)
    if n < 2 or len(set(xs)) < 2: return float("nan"), float("nan"), float("nan"), float("nan")
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    a = my - b * mx
    r = [y - a - b * x for x, y in zip(xs, ys)]
    return a, b, math.sqrt(sum(e * e for e in r) / n), max(abs(e) for e in r)


def label(s):
    return "L%-2d m%d %s %s" % (s["layer"], s["module"], "T" if s["top"] else "B", "A" if s["axial"] else "S")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("prefix")
    ap.add_argument("--ref", help="prefix of a reference export to compare the geometry with")
    ap.add_argument("--min-hits", type=int, default=3, help="min single-strip clusters for a fit")
    args = ap.parse_args()

    geo, sensors = load(args.prefix)
    ref = load(args.ref)[1] if args.ref else None

    w = defaultdict(list); su = defaultdict(list); ref_dw = defaultdict(list); ref_du = defaultdict(list)
    nh = missing = name_mismatch = 0; d_java = 0.0
    for line in open(args.prefix + "_hits.jsonl"):
        for h in json.loads(line)["hits"]:
            key = (h["layer"], h["module"])
            s = sensors.get(key)
            if s is None:
                missing += 1; continue
            if h.get("sensor", s["name"]) != s["name"]: name_mismatch += 1
            loc = to_local(s, h["global"])
            if "local" in h: d_java = max(d_java, max(abs(a - b) for a, b in zip(loc, h["local"])))
            w[key].append(loc[2]); nh += 1
            if h.get("nstrips") == 1: su[key].append((strip_of(h["cell_id"]), loc[0]))
            if ref and key in ref:
                lr = to_local(ref[key], h["global"])
                ref_dw[key].append(lr[2]); ref_du[key].append(lr[0] - loc[0])

    print("detector %s: %d sensors, %d clusters checked (no sensor: %d, name mismatch: %d)"
          % (geo["detector"], len(sensors), nh, missing, name_mismatch))
    print("max |local(recomputed) - local(Java)| = %.2e mm" % d_java)

    fails = []
    print("\n== 1. local w of all clusters [mm] (thickness 0.200 thin / 0.320 thick)")
    print("sensor        thick  N     mean w      rms w      max|w|")
    for key in sorted(sensors):
        s = sensors[key]; n, m, r, mx = stats(w[key])
        print("%-12s  %.3f %5d  %+.3e  %.3e  %.3e" % (label(s), s["thickness"], n, m, r, mx))
        if n and mx > W_TOL: fails.append("%s: max|w| = %.3g mm" % (label(s), mx))
    allw = [abs(x) for v in w.values() for x in v]
    if allw: print("all sensors: max |w| = %.3e mm" % max(allw))

    for thin in (False, True):
        print("\n== 2%s. u vs strip, single-strip clusters, fit u = a + b*strip  [%s]"
              % ("b" if thin else "a", "thin L1-L4: non-linear numbering expected, informational"
                 if thin else "thick L5-L14"))
        print("sensor        N    strips      pitch     a [mm]       b [mm]      b/pitch    rms res    max|res|")
        worst = 0.0
        for key in sorted(sensors):
            s = sensors[key]
            if bool(s["thin"]) != thin: continue
            pts = su[key]
            if len(pts) < args.min_hits:
                print("%-12s %4d  (too few single-strip clusters)" % (label(s), len(pts))); continue
            a, b, rms, mx = linfit([p[0] for p in pts], [p[1] for p in pts])
            p = s["readout_pitch"]
            print("%-12s %4d  %4d-%-4d  %.3f  %+10.4f  %+.8f  %+8.5f  %.3e  %.3e" % (
                label(s), len(pts), min(q[0] for q in pts), max(q[0] for q in pts), p, a, b, b / p, rms, mx))
            if not thin:
                worst = max(worst, rms)
                if rms > U_RMS_TOL or abs(abs(b) - p) > PITCH_TOL:
                    fails.append("%s: u-vs-strip rms %.3g mm, b = %.6g" % (label(s), rms, b))
        if not thin: print("thick sensors: worst residual rms = %.3e mm" % worst)

    if ref:
        print("\n== 3. geometry vs reference %s" % args.ref)
        print("   dt = t - t_ref projected on the reference (u, v, w) [mm]; rotation R_ref^T R as angles about")
        print("   the reference (u, v, w) [mrad]; <w_ref>, <u_ref - u>: mean of this file's clusters on the ref planes")
        print("sensor           du        dv        dw     rot_u     rot_v     rot_w   <w_ref>  <u_ref-u>")
        for key in sorted(sensors):
            s = sensors[key]; r = ref.get(key)
            if r is None: print("%-12s  (not in reference)" % label(s)); continue
            dt = sub(s["translation"], r["translation"])
            d = [dot(dt, r[a]) for a in ("u", "v", "w")]
            # D = R_ref^T R, with R columns (u, v, w): D_ij = e_i(ref) . e_j(new)
            ax = ("u", "v", "w")
            D = [[dot(r[ax[i]], s[ax[j]]) for j in range(3)] for i in range(3)]
            om = [(D[2][1] - D[1][2]) / 2, (D[0][2] - D[2][0]) / 2, (D[1][0] - D[0][1]) / 2]
            mw = stats(ref_dw[key])[1]; mu = stats(ref_du[key])[1]
            print("%-12s %+8.4f  %+8.4f  %+8.4f  %+8.3f  %+8.3f  %+8.3f  %+8.4f  %+8.4f" % (
                label(s), d[0], d[1], d[2], 1e3 * om[0], 1e3 * om[1], 1e3 * om[2], mw, mu))

    print("\nRESULT: %s" % ("OK" if not fails else "FAIL"))
    for f in fails: print("  " + f)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
