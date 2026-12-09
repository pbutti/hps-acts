#!/usr/bin/env python3
"""Per-crossing material on the sensors: Geant4 (by material) vs the hps-acts tracking geometry vs the expectation
from the detector description. Input of the beam-view maps (macros/hps_module_beamview.C) and of the checks.

Inputs (same rays: same --seed and ray options in material_recording.py and material_validation.py):
  --g4            Geant4 material recording
  --acts-silicon  material_validation.py *_propagated.root, sensorMaterial "silicon" (the tracking geometry)
  --acts-mapped   optional, the same for sensorMaterial "mapped"
  --expectation   sensor_material_expectation.py output

For every ACTS sensor crossing of every ray:
  - Geant4: the recorded steps of the same ray that belong to a sensor (silicon, or within --max-distance of a
    silicon step of that ray: the rule of material_mapping.py) are assigned to the nearest ACTS crossing (the ACTS
    mapper's rule; step position = the recorded pre-step point, as the mapper sees it). Their X/X0 is summed in
    total ("g4": what the mapping puts on this sensor). The steps within the own-module window of the crossing
    (--own-window) are split per material of the expectation (identified by density, hps_material.DENSITY_TOL),
    the rest of them is "other" (own-module material not in the expectation); the steps beyond the window are
    "near": material of another module, e.g. the hybrid of the paired half-module of the layer when the ray
    passes just outside that module's sensor, which the mapping rule attaches to this sensor.
  - tracking geometry: the X/X0 the ACTS navigator collects on that sensor (silicon model, and mapped if given).
  - expectation: X/X0 per material of the layers whose footprint contains the crossing's local point, the region
    (bitmask of those materials) and the distance to the nearest footprint edge.
All X/X0 are at normal incidence (x |cos|, cos = ray direction . sensor normal).

Output: <out>.root with trees "crossings" (one row per crossing) and "sensors" (outlines, for the macros), and
<out>.json (summary per sensor and region). Columns of "crossings":
  ray event sensor mlayer top axial hole(0 none, 1 hole, 2 slot) x y z (global, tracking frame) u v (local)
  phi tanl cos trk_si trk_map(-1 if none) g4 g4_<material> g4_other g4_near exp exp_<material> region edge full
  active

--check: exit 1 unless
  - rays match between the files: rays present in only one file (e.g. an ACTS propagation failure) are left out
    and listed in the JSON, at most --max-missing (fraction) of them;
  - Geant4 silicon at full crossings = the expected silicon (0.2%) for >= 99.9% of them;
  - tracking silicon = Geant4 silicon per full crossing (0.2%) for >= 99.9% of them;
  - per sensor and region (full crossings >= --edge-tol from any footprint edge, >= 20 of them): the mean Geant4
    own-module X/X0 of each expected material within --tolerance (relative to the region total) of the expectation;
  - (--min-coverage) the fraction of 2 x 2 mm cells of each sensor's active area with a crossing.
"other" and "near" material are reported, not failed.

usage: material_maps.py --geometry g.json --g4 g4.root --acts-silicon s_propagated.root [--acts-mapped ...]
                        --expectation expect.json -o maps [--check]
"""
import argparse
import json
import re
import sys

import awkward as ak
import numpy as np
import uproot

import hps_material as hm
import sensor_material_expectation as sme

NAME_RE = re.compile(r"module_L([0-9])([tb])_halfmodule_(axial|stereo)(_hole|_slot)?")


# ------------------------------------------------------------------------------------------------ geometry
def sensor_table(geometryJson):
    """Per sensor (index order = geo.sensors): name, gid, mlayer, top, axial, hole, origin/eu/ev/normal (global),
    silicon and active local rectangles, thickness."""
    import acts
    geo = hm.buildTrackingGeometry(geometryJson)
    spec = {s["name"]: s for s in json.load(open(geometryJson))["sensors"]}
    gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
    rows = []
    for s in geo.sensors:
        sf = s.surface
        x0, y0, x1, y1 = list(sf.bounds.values())[:4]
        o = np.array(sf.localToGlobal(gctx, acts.Vector2(0, 0), acts.Vector3(1, 0, 0)))
        eu = np.array(sf.localToGlobal(gctx, acts.Vector2(1, 0), acts.Vector3(1, 0, 0))) - o
        ev = np.array(sf.localToGlobal(gctx, acts.Vector2(0, 1), acts.Vector3(1, 0, 0))) - o
        n = np.cross(eu, ev)
        js = spec[s.name]
        ac, ah = js["active_center"], js["active_half_lengths"]
        m = NAME_RE.search(s.name)
        rows.append(dict(
            name=s.name, gid=hm._gid(sf.geometryId), mlayer=int(m.group(1)), top=int(m.group(2) == "t"),
            axial=int(m.group(3) == "axial"), hole={None: 0, "_hole": 1, "_slot": 2}[m.group(4)],
            origin=o, eu=eu, ev=ev, normal=n / np.linalg.norm(n), thickness=float(sf.thickness),
            si=(x0, y0, x1, y1), active=(ac[0] - ah[0], ac[1] - ah[1], ac[0] + ah[0], ac[1] + ah[1]),
            centre=((x0 + x1) / 2, (y0 + y1) / 2)))
    return rows


def corners_global(row, rect):
    x0, y0, x1, y1 = rect
    return [row["origin"] + a * row["eu"] + b * row["ev"] for a, b in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))]


# ------------------------------------------------------------------------------------------------ inputs
G4_BRANCHES = ["event_id", "v_phi", "v_eta", "mat_x", "mat_y", "mat_z", "mat_step_length", "mat_X0", "mat_rho"]
ACTS_BRANCHES = ["event_id", "v_phi", "v_eta", "sur_id", "sur_x", "sur_y", "sur_z", "mat_step_length", "mat_X0"]


def load_sorted(path, branches):
    a = uproot.open(str(path))["material_tracks"].arrays(branches, library="ak")
    keys = (ak.to_numpy(a["event_id"]), ak.to_numpy(a["v_phi"]), ak.to_numpy(a["v_eta"]))
    order = np.lexsort((keys[2], keys[1], keys[0]))
    return a[order]


def ray_keys(a):
    k = np.zeros(len(a), dtype=[("e", np.int64), ("p", np.float64), ("t", np.float64)])
    k["e"], k["p"], k["t"] = ak.to_numpy(a["event_id"]), ak.to_numpy(a["v_phi"]), ak.to_numpy(a["v_eta"])
    return k


def same_rays(a, b):
    return len(a) == len(b) and bool(np.all(ray_keys(a) == ray_keys(b)))


def common_rays(a, b):
    """Restrict two key-sorted ray sets to their common rays; returns (a, b, keys only in a, keys only in b)."""
    ka, kb = ray_keys(a), ray_keys(b)
    _, ia, ib = np.intersect1d(ka, kb, assume_unique=True, return_indices=True)
    onlyA = np.setdiff1d(ka, kb, assume_unique=True)
    onlyB = np.setdiff1d(kb, ka, assume_unique=True)
    return a[np.sort(ia)], b[np.sort(ib)], onlyA, onlyB


# ------------------------------------------------------------------------------------------------ crossings
def chunk_crossings(g, s, materials, xwin, dmax, ownWindow):
    """Per ACTS crossing of a chunk of matched rays: Geant4 X/X0 assigned to it: total ("w", all steps the mapping
    rule gives it), own module ("own", steps within ownWindow of the crossing) split by material, silicon path.
    Returns a dict of flat numpy arrays (one entry per crossing) and the ray index per crossing (chunk-local)."""
    sel = (g["mat_x"] > xwin[0]) & (g["mat_x"] < xwin[1])
    st = ak.zip({"x": g["mat_x"][sel], "y": g["mat_y"][sel], "z": g["mat_z"][sel],
                 "L": g["mat_step_length"][sel], "X0": g["mat_X0"][sel], "rho": g["mat_rho"][sel] / hm.G_CM3})
    si = np.abs(st["X0"] - hm.SILICON_X0) < hm.SILICON_X0_TOL
    sis = st[si]
    pr = ak.cartesian([st, sis], nested=True)
    d2 = (pr["0"].x - pr["1"].x) ** 2 + (pr["0"].y - pr["1"].y) ** 2 + (pr["0"].z - pr["1"].z) ** 2
    keep = ak.fill_none(ak.any(d2 <= dmax * dmax, axis=-1), False)
    st = st[keep]
    cr = ak.zip({"x": s["sur_x"], "y": s["sur_y"], "z": s["sur_z"]})
    pr = ak.cartesian([st, cr], nested=True)
    d2 = (pr["0"].x - pr["1"].x) ** 2 + (pr["0"].y - pr["1"].y) ** 2 + (pr["0"].z - pr["1"].z) ** 2
    near = ak.fill_none(ak.argmin(d2, axis=-1), -1)
    own = ak.fill_none(ak.min(d2, axis=-1), np.inf) <= ownWindow * ownWindow
    w = st["L"] / st["X0"]
    wown = ak.where(own, w, 0.0)
    fields = {"near": near, "w": w, "own": wown,
              "lsi": ak.where(np.abs(st["X0"] - hm.SILICON_X0) < hm.SILICON_X0_TOL, st["L"], 0.0)}
    for m, d in materials.items():
        fields[m] = ak.where(np.abs(st["rho"] / d["density_g_cm3"] - 1) < hm.DENSITY_TOL, wown, 0.0)
    steps = ak.zip(fields)
    k = ak.local_index(s["sur_x"])
    pc = ak.cartesian([k, steps], nested=True)
    mine = pc["1"].near == pc["0"]
    out = {}
    for f in fields:
        if f == "near":
            continue
        out[f] = ak.to_numpy(ak.flatten(ak.sum(ak.where(mine, pc["1"][f], 0.0), axis=-1)))
    nsteps = ak.to_numpy(ak.sum(keep, axis=-1))
    nassigned = ak.to_numpy(ak.sum(near >= 0, axis=-1))
    ray = ak.to_numpy(ak.flatten(ak.broadcast_arrays(ak.local_index(s["event_id"], axis=0), s["sur_x"])[0]))
    return out, ray, int(nsteps.sum() - nassigned.sum())


def build(args):
    sensors = sensor_table(args.geometry)
    gidx = {r["gid"]: i for i, r in enumerate(sensors)}
    expect = json.load(open(args.expectation))
    materials = expect["materials"]
    g4 = load_sorted(args.g4, G4_BRANCHES)
    si = load_sorted(args.acts_silicon, ACTS_BRANCHES)
    mp = load_sorted(args.acts_mapped, ACTS_BRANCHES) if args.acts_mapped else None
    status = {"rays_g4": len(g4), "rays_acts": len(si)}
    # rays missing on one side (e.g. an ACTS propagation that failed) are reported and left out
    g4, si, onlyG4, onlyActs = common_rays(g4, si)
    status["rays_only_g4"] = [[int(k["e"]), float(k["p"]), float(k["t"])] for k in onlyG4[:100]]
    status["rays_only_acts"] = [[int(k["e"]), float(k["p"]), float(k["t"])] for k in onlyActs[:100]]
    status["rays_missing"] = int(len(onlyG4) + len(onlyActs))
    status["rays_used"] = len(si)
    if mp is not None:
        if not same_rays(si, mp):
            si, mp, onlySi, onlyMp = common_rays(si, mp)
            _, g4, _, _ = common_rays(si, g4)
            status["rays_missing"] += int(len(onlySi) + len(onlyMp))
            status["rays_used"] = len(si)
        status["rays_match_mapped"] = bool(ak.all(ak.flatten(mp["sur_id"] == si["sur_id"])))
    status["rays_match"] = status["rays_missing"] <= args.max_missing * max(status["rays_g4"], 1) \
        and status["rays_used"] > 0
    if not status["rays_match"] or not status.get("rays_match_mapped", True):
        return None, status, sensors, expect
    # own-module window: the farthest layer surface of any module from its sensor plane, + 1 mm
    ownWindow = args.own_window if args.own_window is not None else 1.0 + max(
        abs(l["dw"]) + l["thickness"] / 2 for ls in expect["sensors"].values() for l in ls)
    status["own_window_mm"] = ownWindow
    xs = [r["origin"][0] for r in sensors]
    xwin = (min(xs) - args.max_distance - 5, max(xs) + args.max_distance + 5)

    cols = {k: [] for k in ["ray", "lsi", "w", "own"] + list(materials)}
    unassigned = 0
    for i0 in range(0, len(si), args.chunk):
        out, ray, una = chunk_crossings(g4[i0:i0 + args.chunk], si[i0:i0 + args.chunk], materials, xwin,
                                        args.max_distance, ownWindow)
        unassigned += una
        cols["ray"].append(ray + i0)
        for f in out:
            cols[f].append(out[f])
    c = {k: np.concatenate(v) if v else np.zeros(0) for k, v in cols.items()}
    status["g4_steps_without_crossing"] = unassigned

    ray = c["ray"].astype(np.int64)
    gid = ak.to_numpy(ak.flatten(si["sur_id"])).astype(np.int64)
    sidx = np.array([gidx[g] for g in gid], np.int32)
    P = np.stack([ak.to_numpy(ak.flatten(si[f])) for f in ("sur_x", "sur_y", "sur_z")], 1)
    phi = ak.to_numpy(si["v_phi"])[ray]
    eta = ak.to_numpy(si["v_eta"])[ray]
    D = np.stack([np.cos(phi) / np.cosh(eta), np.sin(phi) / np.cosh(eta), np.tanh(eta)], 1)
    O = np.array([r["origin"] for r in sensors])[sidx]
    EU = np.array([r["eu"] for r in sensors])[sidx]
    EV = np.array([r["ev"] for r in sensors])[sidx]
    N = np.array([r["normal"] for r in sensors])[sidx]
    u = np.einsum("ij,ij->i", P - O, EU)
    v = np.einsum("ij,ij->i", P - O, EV)
    cos = np.abs(np.einsum("ij,ij->i", D, N))
    trk = ak.to_numpy(ak.flatten(si["mat_step_length"] / si["mat_X0"])) * cos
    trk_map = (ak.to_numpy(ak.flatten(mp["mat_step_length"] / mp["mat_X0"])) * cos) if mp is not None \
        else np.full(len(trk), -1.0)

    t = dict(ray=ray, event=ak.to_numpy(si["event_id"])[ray].astype(np.int64), sensor=sidx,
             mlayer=np.array([r["mlayer"] for r in sensors], np.int32)[sidx],
             top=np.array([r["top"] for r in sensors], np.int32)[sidx],
             axial=np.array([r["axial"] for r in sensors], np.int32)[sidx],
             hole=np.array([r["hole"] for r in sensors], np.int32)[sidx],
             x=P[:, 0], y=P[:, 1], z=P[:, 2], u=u, v=v, phi=phi, tanl=np.sinh(eta), cos=cos,
             trk_si=trk, trk_map=trk_map, g4=c["w"] * cos)
    known = np.zeros(len(trk))
    for m in materials:
        t["g4_" + m] = c[m] * cos
        known += t["g4_" + m]
    t["g4_near"] = t["g4"] - c["own"] * cos  # material of other modules the mapping rule gives this crossing
    t["g4_other"] = c["own"] * cos - known   # own-module material not in the expectation
    # expectation (local point relative to the silicon centre = the LCDD sensor box centre)
    for k in ["exp", "edge"] + ["exp_" + m for m in materials]:
        t[k] = np.zeros(len(trk))
    t["region"] = np.zeros(len(trk), np.int32)
    t["active"] = np.zeros(len(trk), np.int32)
    for i, r in enumerate(sensors):
        m = sidx == i
        if not m.any():
            continue
        tot, per, reg, edge = sme.evaluate(expect, r["name"], u[m] - r["centre"][0], v[m] - r["centre"][1])
        t["exp"][m], t["region"][m], t["edge"][m] = tot, reg, edge
        for mat in materials:
            t["exp_" + mat][m] = per[mat]
        a = r["active"]
        t["active"][m] = ((u[m] >= a[0]) & (u[m] <= a[2]) & (v[m] >= a[1]) & (v[m] <= a[3])).astype(np.int32)
    # full crossing: Geant4 silicon path >= 99% of the thickness / cos (not an edge clip)
    thick = np.array([r["thickness"] for r in sensors])[sidx]
    t["full"] = (c["lsi"] * cos >= 0.99 * thick).astype(np.int32)
    return t, status, sensors, expect


# ------------------------------------------------------------------------------------------------ summary, checks
def summarize(t, sensors, expect, args):
    materials = list(expect["materials"])
    good = (t["full"] == 1) & (t["edge"] >= args.edge_tol)
    summ, failures = [], []
    for i, r in enumerate(sensors):
        m_s = t["sensor"] == i
        srow = dict(name=r["name"], n=int(m_s.sum()), n_full=int((m_s & (t["full"] == 1)).sum()), regions={})
        if args.min_coverage is not None:
            a = r["active"]
            nu, nv = max(1, int((a[2] - a[0]) / 2)), max(1, int((a[3] - a[1]) / 2))
            mm = m_s & (t["active"] == 1) & (t["full"] == 1)
            h, _, _ = np.histogram2d(t["u"][mm], t["v"][mm], bins=(nu, nv), range=((a[0], a[2]), (a[1], a[3])))
            srow["coverage"] = float((h > 0).mean())
            if srow["coverage"] < args.min_coverage:
                failures.append(f"{r['name']}: coverage {srow['coverage']:.3f} < {args.min_coverage}")
        for reg in sorted(set(t["region"][m_s & good].tolist())):
            m = m_s & good & (t["region"] == reg)
            n = int(m.sum())
            rr = dict(name=sme.region_name(expect, reg), n=n,
                      g4=float(t["g4"][m].mean()), exp=float(t["exp"][m].mean()),
                      g4_other=float(t["g4_other"][m].mean()), g4_near=float(t["g4_near"][m].mean()),
                      ratio_si=float((t["trk_si"][m] / t["g4"][m]).mean()),
                      exp_ratio_si=float((t["trk_si"][m] / t["exp"][m]).mean()) if (t["exp"][m] > 0).all() else None)
            if (t["trk_map"][m] >= 0).all():
                rr["ratio_map"] = float((t["trk_map"][m] / t["g4"][m]).mean())
            for mat in materials:
                rr["g4_" + mat] = float(t["g4_" + mat][m].mean())
                rr["exp_" + mat] = float(t["exp_" + mat][m].mean())
                if n >= 20 and abs(rr["g4_" + mat] - rr["exp_" + mat]) > args.tolerance * max(rr["exp"], 1e-12):
                    failures.append(f"{r['name']} region {rr['name']}: Geant4 {mat} {100 * rr['g4_' + mat]:.4f} "
                                    f"%X0 vs expected {100 * rr['exp_' + mat]:.4f}")
            srow["regions"][rr["name"]] = rr
        summ.append(srow)
    full = t["full"] == 1
    fs = full & (t["exp_Silicon"] > 0)
    si_ok = np.abs(t["g4_Silicon"][fs] / t["exp_Silicon"][fs] - 1) < 0.002
    trk_ok = np.abs(t["trk_si"][full] / t["g4_Silicon"][full] - 1) < 0.002
    glob = dict(crossings=int(len(t["ray"])), full=int(full.sum()), near_edge=int((t["edge"] < args.edge_tol).sum()),
                g4_si_vs_expected_ok=float(si_ok.mean()) if len(si_ok) else None,
                trk_si_vs_g4_si_ok=float(trk_ok.mean()) if len(trk_ok) else None)
    if glob["g4_si_vs_expected_ok"] is None or glob["g4_si_vs_expected_ok"] < 0.999:
        failures.append(f"Geant4 silicon = expected silicon (0.2%) for only {glob['g4_si_vs_expected_ok']}")
    if glob["trk_si_vs_g4_si_ok"] is None or glob["trk_si_vs_g4_si_ok"] < 0.999:
        failures.append(f"tracking silicon = Geant4 silicon (0.2%) for only {glob['trk_si_vs_g4_si_ok']}")
    return glob, summ, failures


def _typed(v):
    """int columns as int32 (ray, event as int64), float columns as float64: fixed types for the ROOT macros."""
    v = np.asarray(v)
    return v.astype(np.int32) if v.dtype.kind in "iub" else v.astype(np.float64)


def _tree(f, name, cols):
    """A TTree (uproot >= 5.7 writes an RNTuple for f[name] = dict; the macros read TTrees)."""
    f.mktree(name, {k: v.dtype for k, v in cols.items()})
    f[name].extend(cols)


def write_root(path, t, sensors):
    with uproot.recreate(path) as f:
        _tree(f, "crossings", {k: (np.asarray(v, np.int64) if k in ("ray", "event") else _typed(v))
                               for k, v in t.items()})
        srows = {k: [] for k in ["sensor", "mlayer", "top", "axial", "hole", "thickness", "xbeam"] +
                 [f"{p}{a}{i}" for p in ("s", "a") for a in ("y", "z") for i in range(4)]}
        for i, r in enumerate(sensors):
            for k in ("mlayer", "top", "axial", "hole", "thickness"):
                srows[k].append(r[k])
            srows["sensor"].append(i)
            srows["xbeam"].append(r["origin"][0])
            for p, rect in (("s", r["si"]), ("a", r["active"])):
                for j, cg in enumerate(corners_global(r, rect)):
                    srows[f"{p}y{j}"].append(cg[1]); srows[f"{p}z{j}"].append(cg[2])
        _tree(f, "sensors", {k: _typed(v) for k, v in srows.items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--g4", required=True)
    ap.add_argument("--acts-silicon", required=True)
    ap.add_argument("--acts-mapped")
    ap.add_argument("--expectation", required=True)
    ap.add_argument("-o", "--output", required=True, help="output base name (.root, .json)")
    ap.add_argument("--max-distance", type=float, default=hm.ASSOCIATION_DISTANCE)
    ap.add_argument("--own-window", type=float, default=None,
                    help="mm from the crossing within which Geant4 material is the sensor's own module "
                         "(default: from the expectation, farthest module layer + 1 mm)")
    ap.add_argument("--edge-tol", type=float, default=0.5, help="mm from a footprint edge excluded from the checks")
    ap.add_argument("--tolerance", type=float, default=0.01)
    ap.add_argument("--min-coverage", type=float, default=None)
    ap.add_argument("--max-missing", type=float, default=1e-5,
                    help="fraction of rays allowed in only one of the files (left out, listed in the JSON)")
    ap.add_argument("--chunk", type=int, default=20000, help="rays per processing chunk")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()

    t, status, sensors, expect = build(a)
    failures = []
    if t is None:
        failures.append(f"rays do not match: {status}")
        glob, summ = {}, []
    else:
        write_root(a.output + ".root", t, sensors)
        glob, summ, failures = summarize(t, sensors, expect, a)
    out = dict(status=status, global_=glob, sensors=summ, failures=failures)
    json.dump(out, open(a.output + ".json", "w"), indent=1)

    print("rays: " + str({k: v for k, v in status.items() if not k.startswith("rays_only")}))
    for k in ("rays_only_g4", "rays_only_acts"):
        for r in status.get(k, [])[:10]:
            print(f"  {k}: event {r[0]} phi {r[1]:.6f} eta {r[2]:.6f}")
    for k, v in glob.items():
        print(f"  {k}: {v}")
    print("\nper sensor and region (full crossings >= %.1f mm from footprint edges): mean %%X0, ratios" % a.edge_tol)
    print(f"  {'sensor':<36} {'region':<30} {'n':>6} {'G4':>7} {'exp':>7} {'other':>7} {'trk/G4':>7} "
          f"{'trk/exp':>7} {'map/G4':>7} {'near':>7}")
    for s in summ:
        short = re.sub(r"module_|_halfmodule|_sensor0", "", s["name"])
        cov = f" cov {s['coverage']:.2f}" if "coverage" in s else ""
        for rname, r in s["regions"].items():
            er = f"{r['exp_ratio_si']:.4f}" if r["exp_ratio_si"] is not None else "   -   "
            mr = f"{r['ratio_map']:.4f}" if "ratio_map" in r else "   -   "
            print(f"  {short + cov:<36} {rname:<30} {r['n']:6d} {100 * r['g4']:7.4f} {100 * r['exp']:7.4f} "
                  f"{100 * r['g4_other']:7.4f} {r['ratio_si']:7.4f} {er} {mr} {100 * r['g4_near']:7.4f}")
    for f in failures:
        print("  FAIL ", f)
    print(f"\n{len(failures)} check(s) failed" if failures else "\nall checks passed")
    if a.check and failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
