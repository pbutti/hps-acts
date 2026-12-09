#!/usr/bin/env python3
"""Material and geometry validation, ray by ray on identical rays: Geant4 recording (material_recording.py) vs
the hps-acts tracking geometry seen by the ACTS navigator (material_validation.py *_propagated.root) vs the
hps-java tracking material model.

usage: material_compare.py --geometry geometry.json --g4 geant4_material_tracks.root
                           --acts-silicon acts_silicon_propagated.root [--acts-mapped acts_mapped_propagated.root]
                           [--min-sensors 10] [--json out.json] [--check]

The Geant4 and ACTS files must come from the same --seed / ray settings (rays are matched by event and direction).

Silicon model (sensorMaterial "silicon", the default; hps-java-like):
  1. sensor crossings: an ACTS crossing is matched to the Geant4 silicon steps whose midpoint lies within 2 mm of
     it. A one-sided crossing is an "edge clip" if, in Geant4, the silicon path is < 0.99 x the sensor thickness:
     the ray went through a side face of the silicon box, not through both large faces (any full crossing has a
     path >= thickness). Edge clips are expected from the thin-surface model; anything else is a geometry mismatch.
  2. per matched crossing: X/X0 ACTS / Geant4, and |ACTS crossing point - Geant4 silicon midpoint| (the hps-acts
     sensor surface is the mid-plane of the silicon). Note: the ACTS Geant4 recording stores the pre-step point as
     mat_x/y/z and RootMaterialTrackIo writes mat_s* / mat_e* = mat_x -/+ L/2 (it assumes a midpoint), so the
     true step midpoint is mat_x + L/2 * direction (= mat_e*), computed here explicitly.
  3. hps-java model: sum over the ACTS crossings of thickness / X0_java(Si) / |cos|, cos = ray direction . sensor
     normal (computed here, independent of ACTS), vs ACTS.
Mapped model (sensorMaterial "mapped"), if --acts-mapped is given:
  4. per sensor: mean normal-incidence X/X0 of the Geant4 material associated with the sensor (steps within the
     association distance of its silicon, assigned to the nearest ACTS crossing as the ACTS mapper does) vs the
     mapped slab. Use a Geant4 sample independent of the one used for the map.
  5. per ray: ACTS mapped total vs Geant4 associated total.
Information (rays crossing >= --min-sensors sensors): Geant4 total material upstream of the first sensor, in the
SVT (associated / not associated with a sensor) and downstream of the last sensor up to the end of the recording.

--check exits non-zero if: rays do not match; any one-sided crossing is not an edge clip; edge clips > 1% of the
crossings; ACTS/Geant4 silicon X/X0 per matched crossing outside 1 +- 0.2% for > 0.1% of the crossings; crossing
points differ by > 10 um for > 0.1%; hps-java / ACTS silicon outside 1 +- 0.1%; (mapped) a sensor with >= 200
crossings off by more than max(2%, 4 sigma), or the mean per-ray ratio ACTS mapped / Geant4 outside 1 +- 1%.
"""
import argparse
import collections
import json
import os
import re
import sys
import tempfile

import numpy as np
import uproot

import hps_material as hm

MATCH_DISTANCE = 2.0  # mm, ACTS crossing <-> Geant4 silicon exit point
SENSOR_RE = re.compile(r"module_(L[0-9])([tb])_halfmodule_(axial|stereo)")

BRANCHES = ["event_id", "v_phi", "v_eta", "t_X0", "mat_X0", "mat_step_length", "mat_x", "mat_y", "mat_z",
            "mat_dx", "mat_dy", "mat_dz"]
ACTS_BRANCHES = ["event_id", "v_phi", "v_eta", "t_X0", "mat_X0", "mat_step_length", "sur_id", "sur_x", "sur_y",
                 "sur_z"]


def load(path, branches):
    t = uproot.open(path)["material_tracks"]
    have = set(t.keys())
    return t.arrays([b for b in branches if b in have], library="np")


def key_index(a):
    return {(int(e), float(p), float(q)): i for i, (e, p, q) in enumerate(zip(a["event_id"], a["v_phi"], a["v_eta"]))}


def pct(v, q):
    return float(np.percentile(v, q)) if len(v) else float("nan")


def sensors_from_geometry(geometryJson):
    """geometry id value -> (name, layer label 'L1t axial', thickness, unit normal)"""
    import acts
    geo = hm.buildTrackingGeometry(geometryJson)
    gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
    out = {}
    for s in geo.sensors:
        m = SENSOR_RE.search(s.name)
        label = f"{m.group(1)}{m.group(2)} {m.group(3)}" if m else s.name
        sf = s.surface
        normal = np.array(sf.normal(gctx, sf.center(gctx), acts.Vector3(1, 0, 0)))
        out[hm._gid(sf.geometryId)] = (s.name, label, float(sf.thickness), normal)
    return out


def ray_direction(phi, eta):
    return np.array([np.cos(phi) / np.cosh(eta), np.sin(phi) / np.cosh(eta), np.tanh(eta)])


def acts_crossings(a, i, sensors):
    """(sur_id, point[3], path correction 1/|d.n|, X/X0) per crossing of ray i, in propagation order. The path
    correction is computed from the ray direction and the sensor normal (RootMaterialTrackIo writes
    sur_pathCorrection = 1 for navigator-collected material)."""
    ids = a["sur_id"][i].astype(np.uint64)
    pts = np.stack([a["sur_x"][i], a["sur_y"][i], a["sur_z"][i]], 1) if len(ids) else np.zeros((0, 3))
    tx = a["mat_step_length"][i] / a["mat_X0"][i] if len(ids) else np.zeros(0)
    d = ray_direction(float(a["v_phi"][i]), float(a["v_eta"][i]))
    pc = np.array([1.0 / abs(d @ sensors[int(g)][3]) for g in ids])
    return ids, pts, pc, tx


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--g4", required=True, help="material_recording.py output (same rays as the ACTS files)")
    ap.add_argument("--acts-silicon", required=True, help="material_validation.py *_propagated.root, silicon model")
    ap.add_argument("--acts-mapped", help="material_validation.py *_propagated.root, mapped model")
    ap.add_argument("--min-sensors", type=int, default=10)
    ap.add_argument("--max-distance", type=float, default=hm.ASSOCIATION_DISTANCE)
    ap.add_argument("--json")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()

    sensors = sensors_from_geometry(a.geometry)
    g4 = load(a.g4, BRANCHES)
    si = load(a.acts_silicon, ACTS_BRANCHES)
    gidx = key_index(g4)
    idx = np.array([gidx.get(k, -1) for k in key_index(si)])
    failures, summary = [], {}

    def check(cond, msg):
        print(("  ok    " if cond else "  FAIL  ") + msg)
        if not cond:
            failures.append(msg)

    n_rays = len(idx)
    print(f"rays: {n_rays} ACTS, {len(gidx)} Geant4, {np.sum(idx >= 0)} matched")
    check(n_rays > 0 and np.all(idx >= 0), "every ACTS ray has the identical Geant4 ray")
    summary["rays"] = int(n_rays)

    # ------------------------------------------------------------------ 1-3: silicon model, crossings
    n_cross = n_matched = 0
    edge, mismatch = collections.Counter(), []
    ratios, dpos, java_ratio, g4si_ray, actssi_ray, nsens_ray = [], [], [], [], [], []
    per_layer = collections.defaultdict(lambda: [0, 0.0, 0.0, 0.0])  # n, G4, ACTS, java (sum of X/X0)
    for j, i in enumerate(idx):
        if i < 0:
            continue
        ids, pts, pc, tx = acts_crossings(si, j, sensors)
        X0 = g4["mat_X0"][i]
        sel = np.abs(X0 - hm.SILICON_X0) < hm.SILICON_X0_TOL
        L = g4["mat_step_length"][i][sel]
        # step midpoints (mat_x is the Geant4 pre-step point)
        mids = (np.stack([g4["mat_x"][i][sel], g4["mat_y"][i][sel], g4["mat_z"][i][sel]], 1)
                + 0.5 * L[:, None] * np.stack([g4["mat_dx"][i][sel], g4["mat_dy"][i][sel], g4["mat_dz"][i][sel]], 1))
        txg = L / X0[sel]
        used = np.zeros(len(L), bool)
        java = 0.0
        for k in range(len(ids)):
            n_cross += 1
            name, label, thick, _ = sensors[int(ids[k])]
            java += thick / hm.X0_SI_JAVA_MM * pc[k]
            d = np.linalg.norm(mids - pts[k], axis=1) if len(L) else np.zeros(0)
            m = (d < MATCH_DISTANCE) & ~used
            if not m.any():
                edge["acts-only"] += 1
                mismatch.append(("acts-only", label, float(pts[k][0]), None))
                continue
            used |= m
            path = L[m].sum()
            if path < 0.99 * thick:  # ACTS hits the face, Geant4 clips the box: not a full crossing
                edge["edge clip (ACTS side)"] += 1
                continue
            n_matched += 1
            ratios.append(tx[k] / txg[m].sum())
            dpos.append(d[m].min())
            pl = per_layer[label]
            pl[0] += 1; pl[1] += txg[m].sum(); pl[2] += tx[k]; pl[3] += thick / hm.X0_SI_JAVA_MM * pc[k]
        # Geant4 silicon not matched to any ACTS crossing: cluster by midpoint
        rest = np.where(~used)[0]
        while len(rest):
            c = np.linalg.norm(mids[rest] - mids[rest[0]], axis=1) < MATCH_DISTANCE
            path = L[rest[c]].sum()
            thick = _nearest_thickness(mids[rest[0]], si, sensors)
            if path < 0.99 * thick:
                edge["edge clip (G4 side)"] += 1
            else:
                edge["g4-only"] += 1
                mismatch.append(("g4-only", f"x={mids[rest[0]][0]:.1f}", float(mids[rest[0]][0]), float(path)))
            rest = rest[~c]
        g4si_ray.append(txg.sum()); actssi_ray.append(si["t_X0"][j]); nsens_ray.append(len(ids))
        if len(ids):
            java_ratio.append(java / si["t_X0"][j])
    ratios, dpos, java_ratio = map(np.array, (ratios, dpos, java_ratio))
    n_edge = edge["edge clip (ACTS side)"] + edge["edge clip (G4 side)"]
    n_bad = edge["acts-only"] + edge["g4-only"]
    print(f"\n[1] sensor crossings (ACTS): {n_cross}; matched full crossings {n_matched}; edge clips {n_edge} "
          f"({100 * n_edge / max(n_cross, 1):.3f}%: {dict(edge)}); geometry mismatches {n_bad}")
    for mm in mismatch[:10]:
        print("      mismatch:", mm)
    check(n_bad == 0, "no one-sided crossing other than edge clips")
    check(n_edge <= 0.01 * n_cross, "edge clips <= 1% of the crossings")
    print(f"\n[2] matched crossings, silicon model: X/X0 ACTS/G4 median {np.median(ratios):.5f}, "
          f"0.1%-99.9% [{pct(ratios, 0.1):.5f}, {pct(ratios, 99.9):.5f}]; |dx| median {1e3 * np.median(dpos):.2f} um,"
          f" 99.9% {1e3 * pct(dpos, 99.9):.2f} um, max {1e3 * dpos.max():.2f} um")
    check(np.mean(np.abs(ratios - 1) > 0.002) <= 0.001, "ACTS/G4 silicon X/X0 within 0.2% for >= 99.9% of crossings")
    check(np.mean(dpos > 0.010) <= 0.001, "crossing points within 10 um for >= 99.9% of crossings")
    print(f"\n[3] hps-java model / ACTS silicon, per ray: median {np.median(java_ratio):.5f} "
          f"[{java_ratio.min():.5f}, {java_ratio.max():.5f}] (X0 {hm.X0_SI_JAVA_MM:.3f} vs geometry "
          f"{hm.SILICON_X0:.3f} mm)")
    check(np.all(np.abs(java_ratio - 1) < 0.001), "hps-java / ACTS silicon within 0.1% on every ray")
    print("\n    per sensor layer: mean %X0 per matched crossing (silicon)")
    print("    layer          n      G4    ACTS  hps-java")
    for lab in sorted(per_layer):
        n, g, s_, jv = per_layer[lab]
        print(f"    {lab:<12} {n:6d}  {100 * g / n:.4f}  {100 * s_ / n:.4f}  {100 * jv / n:.4f}")
    nsens_ray = np.array(nsens_ray)
    good = nsens_ray >= a.min_sensors
    summary.update(crossings=n_cross, matched=n_matched, edge_clips=n_edge, mismatches=n_bad,
                   si_ratio_median=float(np.median(ratios)), dx_um_999=1e3 * pct(dpos, 99.9),
                   java_ratio_median=float(np.median(java_ratio)),
                   svt_si_X0_median_g4=float(np.median(np.array(g4si_ray)[good])) if good.any() else None,
                   svt_si_X0_median_acts=float(np.median(np.array(actssi_ray)[good])) if good.any() else None)

    # ------------------------------------------------------------------ 4-5: mapped model
    with tempfile.TemporaryDirectory(prefix="hpsmat_") as tmp:  # the filtered copy (~ the recording's size)
        filt = os.path.join(tmp, "filtered.root")
        hm.filterMaterialTracks(a.g4, filt, maxDistance=a.max_distance)
        gf = load(filt, BRANCHES)
    if a.acts_mapped:
        mp = load(a.acts_mapped, ACTS_BRANCHES)
        midx = key_index(mp)
        sens = collections.defaultdict(lambda: [0, 0.0, 0.0, 0.0])  # n, sum G4 normal X/X0, sum^2, ACTS normal
        ray_ratio = []
        for j, i in enumerate(idx):
            if i < 0:
                continue
            ids, pts, pc, _ = acts_crossings(si, j, sensors)
            jm = midx[(int(si["event_id"][j]), float(si["v_phi"][j]), float(si["v_eta"][j]))]
            mids, _, mpc, mtx = acts_crossings(mp, jm, sensors)
            if len(ids) == 0:
                continue
            P = np.stack([gf["mat_x"][i], gf["mat_y"][i], gf["mat_z"][i]], 1)
            txg = gf["mat_step_length"][i] / gf["mat_X0"][i]
            # assign each Geant4 step to the nearest ACTS crossing (the ACTS mapper's rule)
            near = np.argmin(np.linalg.norm(P[:, None, :] - pts[None, :, :], axis=2), axis=1) if len(P) else []
            g4_per = np.bincount(near, weights=txg, minlength=len(ids)) if len(P) else np.zeros(len(ids))
            mp_per = dict(zip(mids.tolist(), zip(mtx, mpc)))
            for k in range(len(ids)):
                s_ = sens[int(ids[k])]
                v = g4_per[k] / pc[k]
                s_[0] += 1; s_[1] += v; s_[2] += v * v
                tx_m, pc_m = mp_per.get(int(ids[k]), (0.0, 1.0))
                s_[3] += tx_m / pc_m
            if len(ids) >= a.min_sensors and gf["t_X0"][i] > 0:
                ray_ratio.append(mp["t_X0"][jm] / gf["t_X0"][i])
        ray_ratio = np.array(ray_ratio)
        print("\n[4] mapped model, per sensor: mean normal-incidence %X0, Geant4 associated material vs ACTS map")
        print("    sensor                                      n      G4  +- stat    ACTS   ratio")
        worst = 0.0
        for gid in sorted(sens, key=lambda g: sensors[g][0]):
            n, sv, s2, ac = sens[gid]
            mean = sv / n; err = np.sqrt(max(s2 / n - mean * mean, 0) / n); acm = ac / n
            r = acm / mean if mean > 0 else float("nan")
            flag = ""
            if n >= 200 and abs(acm - mean) > max(0.02 * mean, 4 * err):
                flag = "  <-- off"
                failures.append(f"mapped sensor {sensors[gid][0]}: ACTS {acm:.5f} vs G4 {mean:.5f}")
            worst = max(worst, abs(r - 1) if n >= 200 else 0)
            print(f"    {sensors[gid][0]:<42} {n:6d}  {100 * mean:.4f} {100 * err:.4f}  {100 * acm:.4f}  {r:.4f}{flag}")
        check(not any(f.startswith("mapped sensor") for f in failures),
              "every sensor with >= 200 crossings: ACTS map within max(2%, 4 sigma) of Geant4")
        print(f"\n[5] mapped model, rays with >= {a.min_sensors} sensors: ACTS mapped / Geant4 associated total: "
              f"mean {ray_ratio.mean():.4f}, median {np.median(ray_ratio):.4f}, 5%-95% "
              f"[{pct(ray_ratio, 5):.4f}, {pct(ray_ratio, 95):.4f}]")
        check(abs(ray_ratio.mean() - 1) < 0.01, "mean per-ray ACTS mapped / Geant4 associated within 1%")
        summary.update(mapped_ray_ratio_mean=float(ray_ratio.mean()), mapped_worst_sensor=float(worst))

    # ------------------------------------------------------------------ information: where the material is
    rows = []
    for j, i in enumerate(idx):
        if i < 0 or nsens_ray[j] < a.min_sensors:
            continue
        ids, pts, _, _ = acts_crossings(si, j, sensors)
        x0, x1 = pts[:, 0].min() - a.max_distance, pts[:, 0].max() + a.max_distance
        x = g4["mat_x"][i]; tx = g4["mat_step_length"][i] / g4["mat_X0"][i]
        rows.append((tx[x < x0].sum(), gf["t_X0"][i], tx[(x >= x0) & (x <= x1)].sum() - gf["t_X0"][i],
                     tx[x > x1].sum(), g4si_ray[j]))
    if rows:
        r = np.array(rows)
        print(f"\n[info] Geant4 material per ray, rays with >= {a.min_sensors} sensors ({len(r)}), median (90%) %X0:")
        for c, lab in enumerate(["upstream of the first sensor", "SVT, associated with sensors (mapped)",
                                 "SVT, not associated", "downstream of the last sensor", "SVT silicon only"]):
            print(f"    {lab:<40} {100 * np.median(r[:, c]):8.3f}  ({100 * pct(r[:, c], 90):.3f})")
        summary["g4_breakdown_median_X0"] = dict(zip(["upstream", "svt_associated", "svt_other", "downstream",
                                                      "svt_silicon"], map(float, np.median(r, 0))))

    if a.json:
        with open(a.json, "w") as f:
            json.dump(dict(summary, failures=failures), f, indent=1)
    print(f"\n{len(failures)} check(s) failed" if failures else "\nall checks passed")
    if a.check and failures:
        sys.exit(1)


_thick_cache = {}


def _nearest_thickness(p, si, sensors):
    """thickness of the sensor whose plane crossing (from any ACTS ray) is nearest along the beam to point p"""
    if not _thick_cache:
        xs, th = [], []
        for ids, xx in zip(si["sur_id"], si["sur_x"]):
            for g, x in zip(ids, xx):
                xs.append(x); th.append(sensors[int(g)][2])
        _thick_cache["x"] = np.array(xs); _thick_cache["t"] = np.array(th)
    return float(_thick_cache["t"][np.argmin(np.abs(_thick_cache["x"] - p[0]))])


if __name__ == "__main__":
    main()
