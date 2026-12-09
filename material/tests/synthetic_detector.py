"""Synthetic GDML detector built from an hps-acts geometry JSON, for the material workflow unit tests.

Written like the HPS LCDD (detector frame; lcdd_to_gdml.wrap_tracking_frame then rotates it into the tracking
frame), with known material:
  * a silicon box per sensor (JSON half lengths, centred at the JSON "center" in the sensor frame, i.e. on the
    sensor plane, as in the v10-dev LCDD);
  * optionally a carbon-fibre box of the same u/v size, `cfGap` mm upstream of the silicon (module material that
    the mapping must put on the sensor);
  * optionally an aluminium plate `plateGap` mm downstream of the last sensor (material that must stay off the
    sensors).
"""
import json
import math
import xml.etree.ElementTree as ET

import numpy as np

import lcdd_to_gdml

MATERIALS = {  # name: (Z, A [g/mole], density [g/cm3])
    "Silicon": (14, 28.0855, 2.33),
    "CarbonFiber": (6, 12.0107, 1.6),
    "Aluminum": (13, 26.9815, 2.699),
    "Vacuum": (1, 1.00794, 1e-8),
}


def euler_xyz_for(M):
    """GDML rotation angles (x, y, z) [rad] that place a daughter with local->global rotation M.

    G4GDMLReadStructure builds R = Rz(z) Ry(y) Rx(x) and places the daughter with R^-1 (see lcdd_to_gdml.py), so
    R = M^T is decomposed in ZYX order."""
    A = np.asarray(M).T
    if abs(A[2, 0]) < 1 - 1e-12:
        y = -math.asin(A[2, 0])
        x = math.atan2(A[2, 1], A[2, 2])
        z = math.atan2(A[1, 0], A[0, 0])
    else:  # gimbal lock
        y = -math.copysign(math.pi / 2, A[2, 0])
        x = 0.0
        z = math.atan2(-A[0, 1], A[1, 1])
    return x, y, z


def rotation_from_euler_xyz(x, y, z):
    """Inverse of euler_xyz_for: the active rotation of a GDML physvol with angles (x, y, z)."""
    def Rx(a): c, s = math.cos(a), math.sin(a); return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    def Ry(a): c, s = math.cos(a), math.sin(a); return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    def Rz(a): c, s = math.cos(a), math.sin(a); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    return np.linalg.inv(Rz(z) @ Ry(y) @ Rx(x))


def write_gdml(geometryJson, path, cfThickness=0.1, cfGap=0.5, plateThickness=5.0, plateGap=60.0, frame="tracking",
               shift=None):
    """Write the synthetic detector; returns a dict with the sensor list and the material constants used.

    shift: {sensor name prefix: (dx, dy, dz) detector frame [mm]} moves those sensors' boxes (sensitivity tests)."""
    spec = json.load(open(geometryJson))
    gdml = ET.Element("gdml")
    ET.SubElement(gdml, "define")
    mats = ET.SubElement(gdml, "materials")
    for name, (Z, A, rho) in MATERIALS.items():
        m = ET.SubElement(mats, "material", name=name, Z=str(Z))
        ET.SubElement(m, "D", value=repr(rho), unit="g/cm3")
        ET.SubElement(m, "atom", value=repr(A), unit="g/mole")
    solids = ET.SubElement(gdml, "solids")
    structure = ET.SubElement(gdml, "structure")
    ET.SubElement(solids, "box", name="world_box", x="4000", y="4000", z="4000", lunit="mm")
    placements = []

    def box(name, material, full, centre, M):
        ET.SubElement(solids, "box", name=name + "_box", x=repr(float(full[0])), y=repr(float(full[1])), z=repr(float(full[2])),
                      lunit="mm")
        v = ET.SubElement(structure, "volume", name=name)
        ET.SubElement(v, "materialref", ref=material)
        ET.SubElement(v, "solidref", ref=name + "_box")
        placements.append((name, centre, M))

    sensors = []
    zmax = -1e9
    for s in spec["sensors"]:
        u, v, w = (np.array(s[k], float) for k in ("u", "v", "w"))
        if np.dot(np.cross(u, v), w) < 0:  # a box is symmetric: make the placement rotation proper
            w = -w
        M = np.stack([u, v, w], 1)
        T = np.array(s["translation"], float)
        for prefix, dv in (shift or {}).items():
            if s["name"].startswith(prefix):
                T = T + np.asarray(dv, float)
        hu, hv, hw = s["half_lengths"]
        th = 2 * hw
        down = w if w[2] > 0 else -w  # unit normal pointing downstream (detector z is the beam)
        c = T + np.stack([np.array(s[k], float) for k in ("u", "v", "w")], 1) @ np.array(s["center"], float)
        box(s["name"] + "_si", "Silicon", (2 * hu, 2 * hv, th), c, M)
        if cfThickness > 0:
            box(s["name"] + "_cf", "CarbonFiber", (2 * hu, 2 * hv, cfThickness),
                c - (0.5 * th + cfGap + 0.5 * cfThickness) * down, M)
        sensors.append(dict(name=s["name"], thickness=th))
        zmax = max(zmax, T[2])
    if plateThickness > 0:
        box("support_plate", "Aluminum", (600.0, 600.0, plateThickness),
            np.array([0.0, 0.0, zmax + plateGap + 0.5 * plateThickness]), np.eye(3))

    world = ET.SubElement(structure, "volume", name="world_volume")
    ET.SubElement(world, "materialref", ref="Vacuum")
    ET.SubElement(world, "solidref", ref="world_box")
    for name, c, M in placements:
        pv = ET.SubElement(world, "physvol", name=name + "_pv")
        ET.SubElement(pv, "volumeref", ref=name)
        ET.SubElement(pv, "position", name=name + "_pos", x=repr(float(c[0])), y=repr(float(c[1])), z=repr(float(c[2])), unit="mm")
        ax, ay, az = euler_xyz_for(M)
        ET.SubElement(pv, "rotation", name=name + "_rot", x=repr(float(ax)), y=repr(float(ay)), z=repr(float(az)), unit="rad")
    setup = ET.SubElement(gdml, "setup", name="Default", version="1.0")
    ET.SubElement(setup, "world", ref="world_volume")
    if frame == "tracking":
        lcdd_to_gdml.wrap_tracking_frame(gdml)
    ET.ElementTree(gdml).write(path, encoding="UTF-8", xml_declaration=True)
    return dict(sensors=sensors, cfThickness=cfThickness, plateZ=zmax + plateGap)
