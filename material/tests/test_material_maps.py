"""Per-sensor material maps: expectation from the detector description (sensor_material_expectation.py), sensor-
aimed rays (hps_material.sensorRayBoxes), the per-crossing builder and checks (material_maps.py) and the ROOT
macros (macros/), on a synthetic LCDD-like detector with partial, off-centre module material (CF over 70% of the
sensor width, shifted by +0.2 half widths; Kapton over the full sensor; silicon off-centre in its half-module).

The Geant4 tests run the workflow scripts in subprocesses (one Geant4 initialisation per process); they need ACTS
with the Geant4 plugin/examples. The macro tests need the `root` executable.
"""
import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

from conftest import MATERIAL_DIR, REPO

uproot = pytest.importorskip("uproot")
ak = pytest.importorskip("awkward")
import acts  # noqa: E402

import hps_material as hm  # noqa: E402
import material_maps as mm  # noqa: E402
import sensor_material_expectation as sme  # noqa: E402
import synthetic_detector  # noqa: E402

GEOMETRY = os.path.join(REPO, "data", "geometry", "HPS_Run2021Pass2FEE_geometry.json")
LAYERS = [dict(material="Kapton", thickness=0.05, hu=1.0, hv=1.0, du=0.0, dv=0.0, w="up", gap=0.0),
          dict(material="CarbonFiber", thickness=0.2, hu=0.7, hv=1.0, du=0.2, dv=0.0, w="up", gap=0.05)]
SENSOR_OFFSET = (0.7, -1.3)  # silicon position in its half-module (u, v) [mm]
CF_REGION, KAPTON_REGION = "Silicon+CarbonFiber+Kapton", "Silicon+Kapton"
TARGET_RAYS = dict(events=4, tracks=1000)
SENSOR_RAYS = dict(events=2, tracks=250)  # per sensor and event
HPSJAVA = os.environ.get("HPSACTS_HPSJAVA_DIR", os.path.join(REPO, "..", "hps-java"))
PASS2FEE_LCDD = os.path.join(HPSJAVA, "detector-data", "detectors", "HPS_Run2021Pass2FEE", "HPS_Run2021Pass2FEE.lcdd")


def env():
    return dict(os.environ, PYTHONPATH=MATERIAL_DIR + os.pathsep + os.environ.get("PYTHONPATH", ""))


def run(script, *args, cwd, check=True):
    cmd = [sys.executable, os.path.join(MATERIAL_DIR, script), *map(str, args)]
    p = subprocess.run(cmd, cwd=cwd, env=env(), capture_output=True, text=True)
    if check and p.returncode != 0:
        raise AssertionError(f"{script} failed ({p.returncode}):\n{p.stdout[-3000:]}\n{p.stderr[-3000:]}")
    return p


# ---------------------------------------------------------------------------------------- no Geant4 needed
def test_expectation_reads_the_synthetic_half_modules(tmp_path):
    """The parser finds every sensor's half-module and returns the layers that were written (vacuum skipped,
    offsets relative to the silicon, sizes and thicknesses), in the detector and in the tracking-frame GDML."""
    for frame in ("detector", "tracking"):
        info = synthetic_detector.write_gdml(GEOMETRY, tmp_path / f"{frame}.gdml", layers=LAYERS,
                                             sensorOffset=SENSOR_OFFSET, plateThickness=0, frame=frame)
        desc = sme.read_description(tmp_path / f"{frame}.gdml")
        assert len(info["sensors"]) == 40
        for s in info["sensors"]:
            got = sme.sensor_layers(desc, s["name"])
            assert [l["material"] for l in got] == [l["material"] for l in s["layers"]]
            for g, w in zip(got, s["layers"]):
                for k in ("thickness", "hu", "hv", "du", "dv", "dw"):
                    assert g[k] == pytest.approx(w[k], abs=1e-9), (s["name"], g["material"], k)


def test_expectation_units_constants_and_refusals(tmp_path):
    """cm positions and <constant> sizes are converted; a rotated daughter and a missing half-module are refused."""
    gdml = f"""<gdml><define><constant name="sx" value="10"/></define>
<materials><material name="Silicon"><D value="2.33" unit="g/cm3"/></material>
<material name="Vacuum"><D value="1e-10" unit="g/cm3"/></material>
<material name="Kapton"><D value="1.43" unit="g/cm3"/></material></materials>
<solids><box name="m" x="50" y="50" z="5"/><box name="s" x="sx" y="20" z="0.3"/><box name="k" x="1" y="2" z="0.05"/>
</solids><structure>
<volume name="X_sensor_volume"><materialref ref="Silicon"/><solidref ref="s"/></volume>
<volume name="X_k_volume"><materialref ref="Kapton"/><solidref ref="k"/></volume>
<volume name="X_volume"><materialref ref="Vacuum"/><solidref ref="m"/>
 <physvol><volumeref ref="X_sensor_volume"/><position name="p0" x="0.1" y="0" z="0" unit="cm"/></physvol>
 <physvol><volumeref ref="X_k_volume"/><position name="p1" x="0.3" y="0.2" z="-0.02" unit="cm"/></physvol></volume>
<volume name="Y_sensor_volume"><materialref ref="Silicon"/><solidref ref="s"/></volume>
<volume name="Y_volume"><materialref ref="Vacuum"/><solidref ref="m"/>
 <physvol><volumeref ref="Y_sensor_volume"/><rotation name="r" x="0" y="0" z="0.1"/></physvol></volume>
</structure></gdml>"""
    (tmp_path / "t.gdml").write_text(gdml)
    desc = sme.read_description(tmp_path / "t.gdml")
    si, k = sme.sensor_layers(desc, "X_sensor0")
    assert (si["material"], si["hu"], si["hv"], si["thickness"]) == ("Silicon", 5.0, 10.0, 0.3)
    assert (k["material"], k["du"], k["dv"], k["dw"]) == ("Kapton", pytest.approx(2.0), pytest.approx(2.0),
                                                          pytest.approx(-0.2))
    with pytest.raises(NotImplementedError, match="rotated"):
        sme.sensor_layers(desc, "Y_sensor0")
    with pytest.raises(KeyError, match="no volume Z_volume"):
        sme.sensor_layers(desc, "Z_sensor0")


@pytest.mark.skipif(not os.path.exists(PASS2FEE_LCDD), reason=f"{PASS2FEE_LCDD} not found (hps-java checkout)")
def test_expectation_pass2fee_lcdd():
    """The real HPS_Run2021Pass2FEE LCDD: the module material of the plan's table (HPS_ACTS_MATERIAL_PLAN.md)."""
    desc = sme.read_description(PASS2FEE_LCDD)
    names = [s["name"] for s in json.load(open(GEOMETRY))["sensors"]]
    for n in names:
        lay = {l["material"]: l for l in sme.sensor_layers(desc, n)}
        si = lay["Silicon"]
        if "_L1" in n or "_L2" in n:
            assert set(lay) == {"Silicon"} and si["thickness"] == pytest.approx(0.2)
        elif "_L3" in n or "_L4" in n:
            assert set(lay) == {"Silicon", "Kapton", "CarbonFiber", "G10"}
            assert (si["thickness"], 2 * si["hu"], 2 * si["hv"]) == pytest.approx((0.32, 40.34, 100.0))
            assert (lay["Kapton"]["thickness"], 2 * lay["Kapton"]["hu"]) == pytest.approx((0.05, 38.0))
            assert (lay["CarbonFiber"]["thickness"], 2 * lay["CarbonFiber"]["hu"]) == pytest.approx((0.203, 36.02))
            assert lay["G10"]["dv"] == pytest.approx(-85.0)  # hybrid: off the silicon
            assert all(lay[m]["du"] == 0 and lay[m]["dv"] == 0 for m in ("Kapton", "CarbonFiber"))
        else:
            assert set(lay) == {"Silicon", "Kapton"}
            assert (lay["Kapton"]["hu"], lay["Kapton"]["hv"]) == pytest.approx((si["hu"], si["hv"]))


def test_evaluate_regions_and_edges():
    expect = dict(materials={"Silicon": dict(X0_mm=100.0, bit=1), "CarbonFiber": dict(X0_mm=200.0, bit=2)},
                  sensors={"S": [dict(material="Silicon", thickness=0.3, hu=10, hv=20, du=0, dv=0, dw=0),
                                 dict(material="CarbonFiber", thickness=0.2, hu=5, hv=20, du=3, dv=0, dw=-0.5)]})
    u = np.array([0.0, 7.9, -1.5, 8.5, -9.0])
    tot, per, reg, edge = sme.evaluate(expect, "S", u, np.zeros_like(u))
    cf = np.array([1, 1, 1, 0, 0], bool)  # CF covers u in [-2, 8]
    assert np.allclose(per["Silicon"], 0.003)
    assert np.allclose(per["CarbonFiber"], np.where(cf, 0.001, 0.0))
    assert np.allclose(tot, 0.003 + per["CarbonFiber"])
    assert list(reg) == [3, 3, 3, 1, 1]
    assert list(edge) == pytest.approx([2.0, 0.1, 0.5, 0.5, 1.0])
    assert sme.region_name(expect, 3) == "Silicon+CarbonFiber" and sme.region_name(expect, 0) == "none"


def test_sensor_ray_boxes_contain_every_sensor():
    """Each box contains the directions (from the target) of its sensor's four corners and is at most the margin
    (0.5 mm at >= 40 mm from the target: < 0.0125 rad per side) larger."""
    geo = hm.buildTrackingGeometry(GEOMETRY)
    gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
    boxes = hm.sensorRayBoxes(geo)
    assert [b[0] for b in boxes] == [s.name for s in geo.sensors]
    v = np.array(hm.TARGET_TRK)
    for s, (_, (p0, p1), (t0, t1)) in zip(geo.sensors, boxes):
        x0, y0, x1, y1 = list(s.surface.bounds.values())[:4]
        phis, tanls = [], []
        for a, b in ((x0, y0), (x1, y0), (x1, y1), (x0, y1)):
            d = np.array(s.surface.localToGlobal(gctx, acts.Vector2(a, b), acts.Vector3(1, 0, 0))) - v
            phis.append(np.arctan2(d[1], d[0]))
            tanls.append(d[2] / np.hypot(d[0], d[1]))
        assert p0 < min(phis) and max(phis) < p1 and t0 < min(tanls) and max(tanls) < t1, s.name
        assert (p1 - p0) - (max(phis) - min(phis)) < 0.025 and (t1 - t0) - (max(tanls) - min(tanls)) < 0.025, s.name


def test_crossing_association_rules():
    """Hand-made ray: steps go to the nearest crossing; within the own-module window they are split by
    material, beyond it they are "near"; steps > max distance from silicon or outside the SVT window are dropped."""
    R = hm.G_CM3

    def step(x, L, X0, rho):
        return dict(mat_x=x, mat_y=0.0, mat_z=0.0, mat_step_length=L, mat_X0=X0, mat_rho=rho * R)

    steps = [step(99.9, 0.3, 93.66, 2.33), step(99.5, 0.2, 280.0, 1.6),  # crossing 0: silicon + own CF
             step(109.9, 0.3, 93.66, 2.33), step(106.0, 1.0, 162.0, 1.7),  # crossing 1: silicon; G10 4 mm away
             step(125.0, 5.0, 89.0, 2.7),  # 15 mm from silicon: not associated
             step(2000.0, 0.3, 93.66, 2.33)]  # outside the SVT window
    g = ak.Array([{k: [s[k] for s in steps] for k in steps[0]}])
    s = ak.Array([dict(event_id=0, sur_x=[100.0, 110.0], sur_y=[0.0, 0.0], sur_z=[0.0, 0.0])])
    materials = {"Silicon": dict(density_g_cm3=2.33), "CarbonFiber": dict(density_g_cm3=1.6),
                 "G10": dict(density_g_cm3=1.7)}
    out, ray, unassigned = mm.chunk_crossings(g, s, materials, (0.0, 500.0), 10.0, 2.4)
    si, cf, g10 = 0.3 / 93.66, 0.2 / 280.0, 1.0 / 162.0
    assert list(ray) == [0, 0] and unassigned == 0
    assert out["w"] == pytest.approx([si + cf, si + g10])
    assert out["own"] == pytest.approx([si + cf, si])
    assert out["Silicon"] == pytest.approx([si, si])
    assert out["CarbonFiber"] == pytest.approx([cf, 0.0])
    assert out["G10"] == pytest.approx([0.0, 0.0])  # near, not own
    assert out["lsi"] == pytest.approx([0.3, 0.3])


# ---------------------------------------------------------------------------------------- Geant4 + ACTS
@pytest.fixture(scope="module")
def work(tmp_path_factory):
    pytest.importorskip("acts.examples.geant4", reason="ACTS without the Geant4 plugin/examples")
    d = tmp_path_factory.mktemp("maps")
    synthetic_detector.write_gdml(GEOMETRY, d / "det.gdml", layers=LAYERS, sensorOffset=SENSOR_OFFSET)
    t, sr = TARGET_RAYS, SENSOR_RAYS
    run("material_recording.py", "-i", d / "det.gdml", "-o", d / "g4_map.root", "-n", t["events"], "-t", t["tracks"],
        "--seed", 21, cwd=d)
    sensorRays = ["-n", sr["events"], "-t", sr["tracks"], "--seed", 22, "--sensor-rays"]
    run("material_recording.py", "-i", d / "det.gdml", "-o", d / "g4_ill.root", *sensorRays, "--geometry", GEOMETRY,
        cwd=d)
    run("material_mapping.py", "--geometry", GEOMETRY, "-i", d / "g4_map.root", "-o", d / "map", cwd=d)
    run("sensor_material_expectation.py", "--lcdd", d / "det.gdml", "--geometry", GEOMETRY,
        "--recording", d / "g4_ill.root", "-o", d / "expect.json", cwd=d)
    run("material_validation.py", "--geometry", GEOMETRY, "-o", d / "acts_si", *sensorRays, cwd=d)
    run("material_validation.py", "--geometry", GEOMETRY, "-o", d / "acts_map", *sensorRays,
        "--sensor-material", "mapped", "--map", d / "map_map.json", cwd=d)
    return d


def maps(work, out, expectation="expect.json", check=True, extra=()):
    return run("material_maps.py", "--geometry", GEOMETRY, "--g4", work / "g4_ill.root",
               "--acts-silicon", work / "acts_si_propagated.root", "--acts-mapped", work / "acts_map_propagated.root",
               "--expectation", work / expectation, "-o", work / out, "--check", *extra, cwd=work, check=check)


@pytest.fixture(scope="module")
def result(work):
    p = maps(work, "maps")
    assert "all checks passed" in p.stdout
    return json.load(open(work / "maps.json")), uproot.open(work / "maps.root")["crossings"].arrays(library="np")


def test_sensor_rays_cover_every_sensor(work, result):
    """Identical sensor-aimed rays in Geant4 and ACTS; every sensor is crossed by >= its own box's rays."""
    s, t = result
    assert s["status"]["rays_match"] and s["status"]["rays_match_mapped"]
    assert s["status"]["rays_g4"] == 40 * SENSOR_RAYS["events"] * SENSOR_RAYS["tracks"]
    n = np.bincount(t["sensor"][t["full"] == 1], minlength=40)
    assert n.min() >= 0.9 * SENSOR_RAYS["events"] * SENSOR_RAYS["tracks"]


def test_expected_material_and_regions(work, result):
    """Expectation: the synthetic layers with Geant4's X0. Per sensor both regions are seen and, away from the
    footprint edges, Geant4 per material = expectation, tracking silicon / Geant4 = Si / (Si + Kapton [+ CF])."""
    e = json.load(open(work / "expect.json"))
    assert set(e["materials"]) == {"Silicon", "CarbonFiber", "Kapton"}
    assert e["materials"]["Silicon"]["X0_mm"] == pytest.approx(hm.SILICON_X0, abs=hm.SILICON_X0_TOL)
    s, t = result
    x0 = {m: d["X0_mm"] for m, d in e["materials"].items()}
    for row in s["sensors"]:
        th = next(l["thickness"] for l in e["sensors"][row["name"]] if l["material"] == "Silicon")
        si, k, cf = th / x0["Silicon"], 0.05 / x0["Kapton"], 0.2 / x0["CarbonFiber"]
        regs = row["regions"]
        assert set(regs) == {CF_REGION, KAPTON_REGION}, row["name"]
        for name, total in ((CF_REGION, si + k + cf), (KAPTON_REGION, si + k)):
            r = regs[name]
            assert r["n"] >= 20, (row["name"], name)
            assert r["g4"] == pytest.approx(total, rel=2e-3), (row["name"], name)
            assert r["ratio_si"] == pytest.approx(si / total, rel=2e-3), (row["name"], name)
            assert r["g4_near"] < 1e-2 * total and abs(r["g4_other"]) < 1e-3 * total, (row["name"], name)
        assert regs[KAPTON_REGION]["g4_CarbonFiber"] == 0.0


def test_cf_footprint_position(work, result):
    """The CF covers local u in [-0.5, 0.9] half widths of the silicon (offset +0.2): the crossings flagged CF by
    the expectation (and confirmed by Geant4) sit there, i.e. the local frame and the offsets are right."""
    _, t = result
    sensors = mm.sensor_table(GEOMETRY)
    good = (t["full"] == 1) & (t["edge"] > 0.5)
    for i, r in enumerate(sensors):
        hu = (r["si"][2] - r["si"][0]) / 2
        uu = (t["u"] - r["centre"][0]) / hu
        m = good & (t["sensor"] == i)
        has_cf = t["g4_CarbonFiber"][m] > 0
        assert np.all((uu[m][has_cf] > -0.5) & (uu[m][has_cf] < 0.9)), r["name"]
        assert np.all((uu[m][~has_cf] < -0.5) | (uu[m][~has_cf] > 0.9)), r["name"]


def test_homogeneous_map_averages_the_footprint(result):
    """The ACTS map is one slab per sensor, the average over the mapping rays' crossings: between Si + Kapton and
    Si + Kapton + CF; above Geant4 where there is no CF and below it on the CF for L6 and L7, which the target rays
    cover fully (they see only the beam-side edge of L1-L4, where the synthetic CF is absent)."""
    s, _ = result
    strict = 0
    for row in s["sensors"]:
        regs = row["regions"]
        assert regs[KAPTON_REGION]["ratio_map"] > 0.998 and regs[CF_REGION]["ratio_map"] < 1.002, row["name"]
        if "_L6" in row["name"] or "_L7" in row["name"]:
            assert regs[KAPTON_REGION]["ratio_map"] > 1.05, row["name"]
            assert regs[CF_REGION]["ratio_map"] < 0.99, row["name"]
            strict += 1
    assert strict == 16


@pytest.mark.parametrize("change,message", [("thickness", "Geant4 CarbonFiber"), ("offset", "Geant4 CarbonFiber")])
def test_check_detects_a_wrong_expectation(work, result, change, message):
    """Sensitivity: the expectation with the CF 20% thicker, or with its offset mirrored (u sign), fails."""
    e = json.load(open(work / "expect.json"))
    for layers in e["sensors"].values():
        for l in layers:
            if l["material"] == "CarbonFiber":
                if change == "thickness":
                    l["thickness"] *= 1.2
                else:
                    l["du"] = -l["du"]
    json.dump(e, open(work / f"expect_{change}.json", "w"))
    p = maps(work, f"maps_{change}", expectation=f"expect_{change}.json", check=False)
    assert p.returncode == 1
    assert message in p.stdout


@pytest.mark.skipif(shutil.which("root") is None, reason="no root executable")
def test_beamview_macro(work, result, tmp_path):
    out = tmp_path / "bv"
    p = subprocess.run(["root", "-l", "-b", "-q", os.path.join(MATERIAL_DIR, "macros", "hps_module_beamview.C") +
                        f'("{work / "maps.root"}", "{tmp_path / "bv.pdf"}", 2.0, 1.0, "{out}", "unit test")'],
                       capture_output=True, text=True, cwd=tmp_path)
    assert "28 pages + summary" in p.stdout, p.stdout + p.stderr
    assert (tmp_path / "bv.pdf").stat().st_size > 10000
    assert len(list(out.glob("page*.png"))) == 29


@pytest.mark.skipif(shutil.which("root") is None, reason="no root executable")
def test_mat_map_macro(work, tmp_path):
    hm.filterMaterialTracks(work / "g4_map.root", tmp_path / "g4_svt.root")
    p = subprocess.run(["root", "-l", "-b", "-q", os.path.join(MATERIAL_DIR, "macros", "hps_Mat_map.C") +
                        f'("{work / "acts_si_propagated.root"}", "{tmp_path / "g4_svt.root"}", "{tmp_path / "mm"}")'],
                       capture_output=True, text=True, cwd=tmp_path)
    assert p.returncode == 0, p.stdout + p.stderr
    for f in ("Ratio_Val_geant_mat_X0_Eta.png", "Ratio_Val_geant_mat_X0_Phi.png", "geant_mat_map_side.png",
              "Val_mat_X0.png"):
        assert (tmp_path / "mm" / f).stat().st_size > 1000, f


def test_a_missing_ray_is_left_out_and_listed(work, result):
    """A ray missing in the ACTS output (as for a failed propagation) is left out and listed; above --max-missing
    the check fails."""
    t = uproot.open(work / "acts_si_propagated.root")["material_tracks"]
    a = t.arrays(mm.ACTS_BRANCHES, library="ak")
    drop = 7
    keep = np.arange(len(a)) != drop
    with uproot.recreate(work / "acts_si_minus1.root") as f:
        f["material_tracks"] = {k: a[k][keep] for k in mm.ACTS_BRANCHES}
    args = ["--geometry", GEOMETRY, "--g4", work / "g4_ill.root", "--acts-silicon", work / "acts_si_minus1.root",
            "--expectation", work / "expect.json", "--check"]
    p = run("material_maps.py", *args, "-o", work / "maps_minus1", "--max-missing", "1e-4", cwd=work, check=False)
    s = json.load(open(work / "maps_minus1.json"))
    assert p.returncode == 0, p.stdout[-2000:]
    assert s["status"]["rays_missing"] == 1 and s["status"]["rays_used"] == len(a) - 1
    assert s["status"]["rays_only_g4"] == [[int(a["event_id"][drop]), pytest.approx(float(a["v_phi"][drop])),
                                            pytest.approx(float(a["v_eta"][drop]))]]
    p = run("material_maps.py", *args, "-o", work / "maps_minus1_strict", "--max-missing", "0", cwd=work, check=False)
    assert p.returncode == 1 and "rays do not match" in p.stdout
