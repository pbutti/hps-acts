"""lcdd_to_gdml.py: LCDD-only elements removed, tracking-frame wrapper, GDML rotation conventions (no Geant4)."""
import math
import xml.etree.ElementTree as ET

import numpy as np
import pytest

import lcdd_to_gdml
from synthetic_detector import euler_xyz_for, rotation_from_euler_xyz

# p_trk = R p_det: x_trk = z_det, y_trk = x_det, z_trk = y_det
R_TRK = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float)

MINI_LCDD = """<?xml version="1.0" encoding="UTF-8"?>
<lcdd>
  <header><detector name="mini"/></header>
  <iddict/>
  <sensitive_detectors><tracker name="SD"/></sensitive_detectors>
  <limits/><regions/><display/>
  <gdml>
    <define><constant name="world_x" value="2000"/><constant name="world_y" value="2000"/>
            <constant name="world_z" value="3000"/></define>
    <materials><material name="Vacuum" Z="1"><D value="1e-8" unit="g/cm3"/><atom value="1.008"/></material></materials>
    <solids><box name="world_box" x="world_x" y="world_y" z="world_z" lunit="mm"/>
            <box name="s_box" x="10" y="10" z="0.3" lunit="mm"/></solids>
    <structure>
      <volume name="s"><materialref ref="Vacuum"/><solidref ref="s_box"/><sdref ref="SD"/><visref ref="v"/></volume>
      <volume name="world_volume"><materialref ref="Vacuum"/><solidref ref="world_box"/><regionref ref="r"/>
        <physvol><volumeref ref="s"/><physvolid field_name="layer" value="1"/><position name="p" z="100" unit="mm"/>
        </physvol>
      </volume>
    </structure>
    <setup name="Default" version="1.0"><world ref="world_volume"/></setup>
  </gdml>
</lcdd>
"""


def test_tracking_rotation_is_the_hps_frame():
    """The wrapper physvol rotation maps detector -> tracking frame with G4GDML's convention."""
    R = rotation_from_euler_xyz(*(math.radians(a) for a in lcdd_to_gdml.TRACKING_ROTATION_DEG))
    np.testing.assert_allclose(R, R_TRK, atol=1e-12)


@pytest.mark.parametrize("seed", range(5))
def test_euler_round_trip(seed):
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    M = q if np.linalg.det(q) > 0 else -q
    np.testing.assert_allclose(rotation_from_euler_xyz(*euler_xyz_for(M)), M, atol=1e-12)


def test_euler_gimbal_lock():
    np.testing.assert_allclose(rotation_from_euler_xyz(*euler_xyz_for(R_TRK)), R_TRK, atol=1e-12)


@pytest.mark.parametrize("frame", ["tracking", "detector"])
def test_strip_and_wrap(tmp_path, frame):
    src = tmp_path / "mini.lcdd"
    src.write_text(MINI_LCDD)
    out = tmp_path / "mini.gdml"
    kept, dropped = lcdd_to_gdml.convert(str(src), str(out), frame)
    assert dropped == {"sdref": 1, "visref": 1, "regionref": 1, "physvolid": 1}
    root = ET.parse(out).getroot()
    assert root.tag == "gdml"
    for tag in ("header", "iddict", "sensitive_detectors", "sdref", "visref", "regionref", "physvolid"):
        assert root.find(".//" + tag) is None, tag
    world = root.find("setup/world").get("ref")
    if frame == "detector":
        assert world == "world_volume"
        return
    assert world == lcdd_to_gdml.WRAPPER
    wrapper = next(v for v in root.iter("volume") if v.get("name") == world)
    pv = wrapper.find("physvol")
    assert pv.find("volumeref").get("ref") == "world_volume"
    rot = pv.find("rotation")
    assert tuple(float(rot.get(k)) for k in "xyz") == lcdd_to_gdml.TRACKING_ROTATION_DEG
    assert rot.get("unit") == "deg"
    box = next(b for b in root.iter("box") if b.get("name") == lcdd_to_gdml.WRAPPER + "_box")
    # side = sum of the world's full lengths, as a GDML expression of its constants (>= the largest one)
    assert box.get("x") == "(world_x)+(world_y)+(world_z)" == box.get("y") == box.get("z")
