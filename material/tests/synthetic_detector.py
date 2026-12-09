"""Synthetic GDML detector built from an hps-acts geometry JSON, for the material workflow unit tests.

Written like the HPS LCDD (detector frame; lcdd_to_gdml.wrap_tracking_frame then rotates it into the tracking
frame), with known material. Per sensor a half-module volume <prefix>_volume (vacuum box, prefix = sensor name
without _sensor0; box x, y, z = sensor u, v, w) placed so that its daughter <prefix>_sensor_volume, the silicon
(JSON half lengths), is centred at the JSON "center" in the sensor frame, i.e. on the sensor plane. The silicon
sits at `sensorOffset` (u, v) in the half-module, the other daughters are placed relative to it:
  * default: a carbon-fibre box of the silicon's u/v size, `cfGap` mm upstream of the silicon (module material
    that the mapping must put on the sensor);
  * or `layers`: a list of dicts (material, thickness, hu, hv: half sizes as fractions of the silicon's, du, dv:
    centre offsets from the silicon as fractions of its half sizes, w: "up" or "down" side of the silicon, gap):
    partial and off-centre footprints, as the HPS L3/L4 CF and Kapton;
  * optionally an aluminium plate `plateGap` mm downstream of the last sensor (material that must stay off the
    sensors).
sensor_material_expectation.py reads the half-modules the same way as the real LCDD.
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
    "Kapton": (7, 14.0067, 1.43),   # synthetic single-element stand-ins: only the density and X0 matter here
    "G10": (11, 22.9898, 1.70),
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
               shift=None, layers=None, sensorOffset=(0.0, 0.0)):
    """Write the synthetic detector; returns a dict with the sensor list, the layers per sensor (absolute, as
    sensor_material_expectation.sensor_layers reports them) and the material constants used.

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

    def volume(name, material, full, daughters=()):
        ET.SubElement(solids, "box", name=name + "_box", x=repr(float(full[0])), y=repr(float(full[1])),
                      z=repr(float(full[2])), lunit="mm")
        v = ET.SubElement(structure, "volume", name=name)
        ET.SubElement(v, "materialref", ref=material)
        ET.SubElement(v, "solidref", ref=name + "_box")
        for dname, pos in daughters:  # unrotated daughters, as in the HPS half-modules
            pv = ET.SubElement(v, "physvol", name=dname + "_pv")
            ET.SubElement(pv, "volumeref", ref=dname)
            ET.SubElement(pv, "position", name=dname + "_pos", x=repr(float(pos[0])), y=repr(float(pos[1])),
                          z=repr(float(pos[2])), unit="mm")

    def box(name, material, full, centre, M):
        volume(name, material, full)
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
        sgn = 1.0 if np.dot(w, down) > 0 else -1.0  # +w is downstream?
        if layers is None:
            lays = [dict(material="CarbonFiber", thickness=cfThickness, hu=1, hv=1, du=0, dv=0, w="up", gap=cfGap)] \
                if cfThickness > 0 else []
        else:
            lays = layers
        prefix = s["name"].rsplit("_sensor", 1)[0]
        ou, ov = sensorOffset
        daughters = [(prefix + "_sensor_volume", (ou, ov, 0.0))]
        volume(prefix + "_sensor_volume", "Silicon", (2 * hu, 2 * hv, th))
        absl = [dict(material="Silicon", thickness=th, hu=hu, hv=hv, du=0.0, dv=0.0, dw=0.0)]
        ext = [hu + abs(ou), hv + abs(ov), th / 2]
        for k, l in enumerate(lays):
            lhu, lhv, du, dv = l["hu"] * hu, l["hv"] * hv, l["du"] * hu, l["dv"] * hv
            dw = (0.5 * th + l.get("gap", 0.0) + 0.5 * l["thickness"]) * (-sgn if l["w"] == "up" else sgn)
            name = f"{prefix}_layer{k}_volume"
            volume(name, l["material"], (2 * lhu, 2 * lhv, l["thickness"]))
            daughters.append((name, (ou + du, ov + dv, dw)))
            absl.append(dict(material=l["material"], thickness=l["thickness"], hu=lhu, hv=lhv, du=du, dv=dv, dw=dw))
            ext = [max(ext[0], abs(ou + du) + lhu), max(ext[1], abs(ov + dv) + lhv),
                   max(ext[2], abs(dw) + l["thickness"] / 2)]
        # the half-module, placed so that the silicon centre is at c
        volume(prefix + "_volume", "Vacuum", [2 * e + 0.01 for e in ext], daughters)
        placements.append((prefix + "_volume", c - M @ np.array([ou, ov, 0.0]), M))
        sensors.append(dict(name=s["name"], thickness=th, layers=absl))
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
