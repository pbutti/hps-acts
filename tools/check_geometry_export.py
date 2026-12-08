#!/usr/bin/env python3
"""Sanity checks of an hps-java SVT geometry export (SvtGeometryExportDriver).
Usage: check_geometry_export.py <prefix>   (reads <prefix>_geometry.json, <prefix>_hits.jsonl)"""
import json, math, sys
from collections import defaultdict

pre = sys.argv[1]
geo = json.load(open(pre + "_geometry.json"))
S = geo["sensors"]
print("detector %s: %d sensors" % (geo["detector"], len(S)))

def dot(a, b): return sum(x * y for x, y in zip(a, b))
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def sub(a, b): return [x - y for x, y in zip(a, b)]

worst_orth, dets = 0.0, set()
by_lm = {}
for s in S:
    u, v, w = s["u"], s["v"], s["w"]
    worst_orth = max(worst_orth, abs(dot(u, v)), abs(dot(u, w)), abs(dot(v, w)),
                     abs(dot(u, u) - 1), abs(dot(v, v) - 1), abs(dot(w, w) - 1))
    dets.add(round(dot(cross(u, v), w), 6))
    by_lm[(s["layer"], s["module"])] = s
print("max orthonormality error: %.2e, det(R) values: %s" % (worst_orth, sorted(dets)))
print("layer module top axial thin  z_center[mm]  y_center  width x length x thick  pitch  nstrip  stereo_angle[mrad]")
for s in S:
    ang = math.atan2(s["u"][0], s["u"][1])  # angle of measured direction w.r.t. y
    print("%5d %6d %4s %5s %4s %10.3f %9.3f   %6.2f x %6.2f x %5.3f  %.3f  %5d  %8.2f" % (
        s["layer"], s["module"], "T" if s["top"] else "B", "A" if s["axial"] else "S",
        "y" if s["thin"] else "", s["translation"][2], s["translation"][1], s["width"], s["length"],
        s["thickness"], s["readout_pitch"], s["n_readout_strips"], 1e3 * ang))

# hits: recompute local = R^T (global - t) and compare with Java's local
nh = 0
d_local = 0.0
w_by_sensor = defaultdict(list)
missing = 0
for line in open(pre + "_hits.jsonl"):
    ev = json.loads(line)
    for h in ev["hits"]:
        s = by_lm.get((h["layer"], h["module"]))
        if s is None:
            missing += 1
            continue
        d = sub(h["global"], s["translation"])
        loc = [dot(d, s["u"]), dot(d, s["v"]), dot(d, s["w"])]
        d_local = max(d_local, max(abs(a - b) for a, b in zip(loc, h["local"])))
        w_by_sensor[s["name"]].append(loc[2])
        nh += 1
print("\nhits checked: %d (no matching sensor: %d)" % (nh, missing))
print("max |local(recomputed) - local(Java)|: %.3e mm" % d_local)
ws = [abs(x) for v in w_by_sensor.values() for x in v]
print("|w| of file hits on these planes: median %.4f mm, max %.4f mm" % (sorted(ws)[len(ws)//2], max(ws)))
