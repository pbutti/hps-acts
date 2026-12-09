"""Material workflow on a synthetic detector with known material (tests/synthetic_detector.py, built from the
committed HPS_Run2021Pass2FEE geometry JSON): Geant4 recording with the ACTS Geant4 bindings -> filter -> ACTS
material mapping -> sensor material option -> ACTS validation -> material_compare.py.

Geant4 is run in subprocesses (one Geant4 initialisation per process), through the workflow's own scripts.
Needs ACTS built with the Geant4 plugin + examples (acts.examples.geant4); skipped otherwise.
"""
import collections
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from conftest import MATERIAL_DIR, REPO

pytest.importorskip("acts.examples.geant4", reason="ACTS without the Geant4 plugin/examples")
uproot = pytest.importorskip("uproot")
import acts  # noqa: E402
from acts.json import TrackingGeometryMaterialJsonConverter  # noqa: E402

import hps_material as hm  # noqa: E402
import synthetic_detector  # noqa: E402

GEOMETRY = os.path.join(REPO, "data", "geometry", "HPS_Run2021Pass2FEE_geometry.json")
CF_THICKNESS = 0.1  # mm
RAYS = dict(events=4, tracks=1000)  # per sample


def run(script, *args, cwd):
    cmd = [sys.executable, os.path.join(MATERIAL_DIR, script), *map(str, args)]
    env = dict(os.environ, PYTHONPATH=MATERIAL_DIR + os.pathsep + os.environ.get("PYTHONPATH", ""))
    p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if p.returncode != 0:
        raise AssertionError(f"{script} failed ({p.returncode}):\n{p.stdout[-3000:]}\n{p.stderr[-3000:]}")
    return p.stdout


def record(gdml, out, seed, cwd):
    run("material_recording.py", "-i", gdml, "-o", out, "-n", RAYS["events"], "-t", RAYS["tracks"], "--seed", seed,
        cwd=cwd)
    return out


def map_slabs(mapFile):
    """geometry id value -> X/X0 of the homogeneous slab in an ACTS material map JSON"""
    out = {}
    for s in json.load(open(mapFile))["surfaces"]:
        gid = s["target"]["geometry_id"]
        key = acts.GeometryIdentifier(volume=gid.get("volume", 0), layer=gid.get("layer", 0),
                                      sensitive=gid.get("sensitive", 0))
        slab = s["material"]["slab"]
        out[hm._gid(key)] = slab["thickness"] / slab["material"]["radiation_length"]
    return out


def geometry_slabs(geo, tmp_path, name):
    """geometry id value -> X/X0 of the sensor material actually on the geometry"""
    f = tmp_path / f"{name}.json"
    TrackingGeometryMaterialJsonConverter().toFile(acts.TrackingGeometryMaterial.fromGeometry(geo.trackingGeometry),
                                                   str(f))
    return map_slabs(f)


@pytest.fixture(scope="module")
def work(tmp_path_factory):
    d = tmp_path_factory.mktemp("material")
    info = synthetic_detector.write_gdml(GEOMETRY, d / "synthetic.gdml", cfThickness=CF_THICKNESS)
    w = dict(dir=d, info=info, gdml=d / "synthetic.gdml")
    w["rec_map"] = record(w["gdml"], d / "g4_map.root", seed=11, cwd=d)  # mapping sample
    w["rec_val"] = record(w["gdml"], d / "g4_val.root", seed=12, cwd=d)  # independent validation sample
    run("material_mapping.py", "--geometry", GEOMETRY, "-i", w["rec_map"], "-o", d / "map", cwd=d)
    w["map"] = d / "map_map.json"
    return w


def recorded_x0(path, Z):
    a = uproot.open(path)["material_tracks"].arrays(["mat_Z", "mat_X0"], library="np")
    z, x0 = np.concatenate(a["mat_Z"]), np.concatenate(a["mat_X0"])
    sel = np.abs(z - Z) < 0.01
    assert sel.any(), f"no Geant4 steps with Z={Z}"
    return float(np.median(x0[sel]))


# ---------------------------------------------------------------------------------------- no Geant4 needed
def test_default_sensor_material_is_the_json_silicon(tmp_path):
    """sensorMaterial 'silicon' (default) = the geometry JSON slabs = the hps-java model: nothing added."""
    geo = hm.buildTrackingGeometry(GEOMETRY)
    assert hm.applySensorMaterial(geo, "silicon") == 0
    spec = json.load(open(GEOMETRY))
    x0 = {k: v["x0"] for k, v in spec["materials"].items()}
    expected = {s["name"]: sum(sl["thickness"] / x0[sl["material"]] for sl in s["material_slabs"])
                for s in spec["sensors"]}
    got = geometry_slabs(geo, tmp_path, "silicon")
    assert len(got) == len(geo.sensors) == len(expected)
    for s in geo.sensors:
        assert got[hm._gid(s.surface.geometryId)] == pytest.approx(expected[s.name], rel=1e-6)
        assert all(sl["material"] == "Silicon" for sl in next(x for x in spec["sensors"]
                                                              if x["name"] == s.name)["material_slabs"])


def test_sensor_material_option_errors(tmp_path):
    geo = hm.buildTrackingGeometry(GEOMETRY)
    with pytest.raises(ValueError, match="sensorMaterial must be one of"):
        hm.applySensorMaterial(geo, "carbon")
    with pytest.raises(ValueError, match="needs a material map"):
        hm.applySensorMaterial(geo, "mapped")
    with pytest.raises(ValueError, match="is 'silicon'"):
        hm.applySensorMaterial(geo, "silicon", "some_map.json")
    # a map that misses one sensor is refused
    full = tmp_path / "full.json"
    TrackingGeometryMaterialJsonConverter().toFile(acts.TrackingGeometryMaterial.fromGeometry(geo.trackingGeometry),
                                                   str(full))
    j = json.load(open(full))
    j["surfaces"] = j["surfaces"][1:]
    partial = tmp_path / "partial.json"
    json.dump(j, open(partial, "w"))
    with pytest.raises(ValueError, match="no material for 1 of"):
        hm.applySensorMaterial(hm.buildTrackingGeometry(GEOMETRY), "mapped", partial)


# ---------------------------------------------------------------------------------------- Geant4 + ACTS
def test_geant4_frame(work):
    """Geant4 (detector-frame GDML wrapped into the tracking frame) and hps-acts agree on where the silicon is:
    the midpoint of every full silicon crossing lies on an hps-acts sensor plane (silicon centred on the plane).
    The ACTS Geant4 recording stores the pre-step point as mat_x; the midpoint is mat_x + L/2 * direction."""
    geo = hm.buildTrackingGeometry(GEOMETRY)
    gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
    planes = [(np.array(s.surface.center(gctx)), np.array(s.surface.normal(gctx, s.surface.center(gctx),
                                                                           acts.Vector3(1, 0, 0))))
              for s in geo.sensors]
    a = uproot.open(work["rec_val"])["material_tracks"].arrays(
        ["mat_Z", "mat_x", "mat_y", "mat_z", "mat_dx", "mat_dy", "mat_dz", "mat_step_length"], library="np")
    Z = np.concatenate(a["mat_Z"])
    si = np.abs(Z - 14) < 0.01
    L = np.concatenate(a["mat_step_length"])[si]
    P = np.stack([np.concatenate(a[k]) for k in ("mat_x", "mat_y", "mat_z")], 1)[si]
    D = np.stack([np.concatenate(a[k]) for k in ("mat_dx", "mat_dy", "mat_dz")], 1)[si]
    E = P + 0.5 * L[:, None] * D
    full = L > 0.199  # thinnest sensors are 0.2 mm: a full crossing has path >= thickness
    assert full.sum() > 1000
    d = np.min(np.abs(np.stack([(E[full] - c) @ n for c, n in planes], 1)), axis=1)
    assert np.percentile(d, 99.9) < 1e-3, f"silicon midpoints off the sensor planes: max {d.max()} mm"


def test_mapped_material_is_silicon_plus_carbon(work):
    """The map puts silicon + the module carbon fibre on each sensor and keeps the downstream plate off."""
    x0_si, x0_cf = recorded_x0(work["rec_map"], 14), recorded_x0(work["rec_map"], 6)
    assert x0_si == pytest.approx(hm.SILICON_X0, abs=hm.SILICON_X0_TOL)
    slabs = map_slabs(work["map"])
    geo = hm.buildTrackingGeometry(GEOMETRY)
    thick = {s["name"]: s["thickness"] for s in work["info"]["sensors"]}
    # crossings per sensor in the mapping sample
    m = uproot.open(str(work["dir"] / "map_mapped.root"))["material_tracks"].arrays(["sur_id"], library="np")
    n = collections.Counter()
    for ids in m["sur_id"]:
        n.update(set(int(i) for i in ids))
    checked = 0
    for s in geo.sensors:
        gid = hm._gid(s.surface.geometryId)
        expected = thick[s.name] / x0_si + CF_THICKNESS / x0_cf
        assert slabs[gid] < 1.01 * expected, f"{s.name}: {slabs[gid]} > Si + CF {expected} (plate leaked?)"
        if n[gid] >= 50:
            assert slabs[gid] == pytest.approx(expected, rel=0.01), s.name
            checked += 1
    assert checked >= 20, f"only {checked} sensors with >= 50 mapped rays"


def test_without_association_the_plate_leaks(work):
    """Sensitivity: with no step-to-silicon association distance the aluminium plate behind L7 is mapped onto
    the sensors, so the filter in material_mapping.py is needed."""
    d = work["dir"]
    run("material_mapping.py", "--geometry", GEOMETRY, "-i", work["rec_map"], "-o", d / "nofilter",
        "--max-distance", 1e5, cwd=d)
    slabs, ref = map_slabs(d / "nofilter_map.json"), map_slabs(work["map"])
    assert max(slabs[g] / ref[g] for g in ref if ref[g] > 0) > 2.0


def test_mapped_option_applies_the_map(work, tmp_path):
    geo = hm.buildTrackingGeometry(GEOMETRY, sensorMaterial="mapped", materialMap=work["map"])
    got, slabs = geometry_slabs(geo, tmp_path, "mapped"), map_slabs(work["map"])
    for s in geo.sensors:
        gid = hm._gid(s.surface.geometryId)
        assert got[gid] == pytest.approx(slabs[gid], rel=1e-6), s.name


def test_validation_and_compare(work):
    """ACTS navigator material (silicon and mapped models) vs the independent Geant4 sample, with the checks of
    material_compare.py: crossings, positions, X/X0 per crossing, hps-java model, per-sensor map closure."""
    d = work["dir"]
    common = ["--geometry", GEOMETRY, "-n", RAYS["events"], "-t", RAYS["tracks"], "--seed", 12]
    run("material_validation.py", *common, "-o", d / "acts_si", cwd=d)
    run("material_validation.py", *common, "-o", d / "acts_mapped", "--sensor-material", "mapped",
        "--map", work["map"], cwd=d)
    out = run("material_compare.py", "--geometry", GEOMETRY, "--g4", work["rec_val"],
              "--acts-silicon", d / "acts_si_propagated.root", "--acts-mapped", d / "acts_mapped_propagated.root",
              "--json", d / "compare.json", "--check", cwd=d)
    s = json.load(open(d / "compare.json"))
    assert s["failures"] == [] and "all checks passed" in out
    assert s["rays"] == RAYS["events"] * RAYS["tracks"]
    assert s["matched"] > 10000 and s["mismatches"] == 0
    assert s["si_ratio_median"] == pytest.approx(1.0, abs=1e-4)
    assert s["java_ratio_median"] == pytest.approx(hm.SILICON_X0 / hm.X0_SI_JAVA_MM, rel=1e-4)
    assert s["mapped_ray_ratio_mean"] == pytest.approx(1.0, abs=0.01)


def test_compare_detects_a_displaced_sensor_layer(work):
    """Sensitivity: Geant4 detector with the L1 silicon moved 0.3 mm along the beam -> material_compare.py fails."""
    d = work["dir"] / "shifted"
    d.mkdir()
    synthetic_detector.write_gdml(GEOMETRY, d / "shifted.gdml", cfThickness=0, plateThickness=0,
                                  shift={"module_L1": (0.0, 0.0, 0.3)})
    rec = record(d / "shifted.gdml", d / "g4.root", seed=12, cwd=d)
    run("material_validation.py", "--geometry", GEOMETRY, "-n", RAYS["events"], "-t", RAYS["tracks"], "--seed", 12,
        "-o", d / "acts_si", cwd=d)
    cmd = [sys.executable, os.path.join(MATERIAL_DIR, "material_compare.py"), "--geometry", GEOMETRY, "--g4", rec,
           "--acts-silicon", d / "acts_si_propagated.root", "--check"]
    p = subprocess.run(list(map(str, cmd)), cwd=d, capture_output=True, text=True,
                       env=dict(os.environ, PYTHONPATH=MATERIAL_DIR + os.pathsep + os.environ.get("PYTHONPATH", "")))
    assert p.returncode != 0
    assert "FAIL  crossing points within 10 um" in p.stdout
