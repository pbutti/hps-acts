#!/usr/bin/env python3
"""Expected sensor material from the detector description (LCDD or GDML): what Geant4 should find on each sensor.

For every sensor of the hps-acts geometry JSON (name module_L3t_halfmodule_axial_sensor0, prefix
module_L3t_halfmodule_axial) the half-module volume <prefix>_volume of the LCDD is read. Each of its direct
daughters that is not vacuum is a "layer":
  - the sensor silicon <prefix>_sensor_volume,
  - and the module material next to it: Kapton lamination, carbon-fibre support, hybrid, ...
A layer is a box: material, thickness (box z), half sizes (box x, y) and in-plane offset from the sensor
(daughter position minus the sensor's position, in the half-module frame).

The box x / y axes are taken as the sensor's local u / v (the hps-acts surface bounds; checked: the silicon box half
sizes equal the bounds). In the HPS LCDD every daughter has the identity rotation and the module material is
centred on the sensor (offset 0), so the footprint does not depend on the sign convention of u / v. A daughter
with a rotation is refused (not needed so far).

Radiation lengths: Geant4 computes X0 itself; it is taken from a Geant4 material recording (median mat_X0 of the
steps whose density matches the material's, hps_material.DENSITY_TOL), so the expectation uses exactly Geant4's X0.

Output JSON:
  materials: {name: {density_g_cm3, X0_mm, bit}}       bit: region bitmask of this material
  sensors:   {sensor name: [{volume, material, thickness, hu, hv, du, dv, dw}, ...]}

usage: sensor_material_expectation.py --lcdd det.lcdd --geometry geometry.json --recording g4.root -o expect.json
"""
import argparse
import json
import re
import xml.etree.ElementTree as ET

import hps_material as hm

VACUUM_DENSITY = 1e-3  # g/cm3: below this a material is vacuum (the HPS vacua are <= 1e-8)


def _num(v, what):
    try:
        return float(v)
    except (TypeError, ValueError):
        raise ValueError(f"{what}: '{v}' is not a number (expressions are not supported here)")


def read_description(path):
    """{materials: {name: density g/cm3}, solids: {name: element}, constants, volumes: {name: (material, solid,
    daughters)}} with daughters = [(volume, physvol element)]; sizes and placements are parsed when used
    (placement(), box_size()), so expressions elsewhere in the file do not matter."""
    root = ET.parse(path).getroot()
    gdml = root if root.tag == "gdml" else root.find("gdml")
    if gdml is None:
        raise ValueError(f"{path}: no <gdml> element")
    materials = {}
    for m in gdml.iter("material"):
        d = m.find("D")
        if d is not None:
            unit = d.get("unit", "g/cm3")
            if unit != "g/cm3":
                raise ValueError(f"material {m.get('name')}: density unit {unit}")
            materials[m.get("name")] = _num(d.get("value"), f"density of {m.get('name')}")
    positions = {p.get("name"): p for p in gdml.iter("position") if p.get("name")}
    rotations = {r.get("name"): r for r in gdml.iter("rotation") if r.get("name")}
    constants = {c.get("name"): c.get("value") for c in gdml.iter("constant")}
    solids = {b.get("name"): b for b in gdml.find("solids")}  # parsed when used (only the module boxes are)

    volumes = {}
    for v in gdml.find("structure").findall("volume"):
        daughters = [(pv.find("volumeref").get("ref"), pv) for pv in v.findall("physvol")]  # placements parsed lazily
        volumes[v.get("name")] = (v.find("materialref").get("ref"), v.find("solidref").get("ref"), daughters)
    return dict(materials=materials, solids=solids, constants=constants, volumes=volumes,
                positions=positions, rotations=rotations)


def box_size(desc, solid):
    """(x, y, z) full lengths [mm] of a box solid; values may be numbers or names of <constant>s."""
    b = desc["solids"][solid]
    if b.tag != "box":
        raise NotImplementedError(f"solid {solid} is a {b.tag}, only boxes are supported")
    f = LENGTH[b.get("lunit", "mm")]
    return tuple(f * _num(desc["constants"].get(b.get(k), b.get(k)), f"box {solid} {k}") for k in "xyz")


LENGTH = {"mm": 1.0, "millimeter": 1.0, "cm": 10.0, "centimeter": 10.0, "m": 1000.0, "meter": 1000.0}
ANGLE = {"rad": 1.0, "radian": 1.0, "mrad": 1e-3, "milliradian": 1e-3, "deg": 0.017453292519943295,
         "degree": 0.017453292519943295}


def placement(desc, pv):
    """(position (x, y, z) mm, rotation angles (x, y, z) rad) of a physvol; numbers or <constant> names."""
    def val(e, k, what):
        return _num(desc["constants"].get(e.get(k, "0"), e.get(k, "0")), what)
    p = pv.find("position")
    if p is None and pv.find("positionref") is not None:
        p = desc["positions"][pv.find("positionref").get("ref")]
    pos = (0.0, 0.0, 0.0) if p is None else tuple(val(p, k, "position") * LENGTH[p.get("unit", "mm")] for k in "xyz")
    r = pv.find("rotation")
    if r is None and pv.find("rotationref") is not None:
        r = desc["rotations"][pv.find("rotationref").get("ref")]
    rot = (0.0, 0.0, 0.0) if r is None else tuple(val(r, k, "rotation") * ANGLE[r.get("unit", "rad")] for k in "xyz")
    return pos, rot


def sensor_prefix(name):
    return re.sub(r"_sensor\d+$", "", name)


def sensor_layers(desc, sensorName):
    """Layers (dicts, without X0) of one sensor; the silicon is the layer whose volume is <prefix>_sensor_volume."""
    prefix = sensor_prefix(sensorName)
    module, sensorVol = prefix + "_volume", prefix + "_sensor_volume"
    if module not in desc["volumes"]:
        raise KeyError(f"{sensorName}: no volume {module} in the description")
    daughters = desc["volumes"][module][2]
    sens = [d for d in daughters if d[0] == sensorVol]
    if len(sens) != 1:
        raise KeyError(f"{sensorName}: {len(sens)} placements of {sensorVol} in {module}")
    p0, _ = placement(desc, sens[0][1])
    layers = []
    for vol, pv in daughters:
        material, solid, _ = desc["volumes"][vol]
        if desc["materials"].get(material, 0.0) < VACUUM_DENSITY:
            continue
        p, r = placement(desc, pv)
        if any(abs(a) > 1e-9 for a in r):
            raise NotImplementedError(f"{vol} in {module} is rotated {r}")
        x, y, z = box_size(desc, solid)
        layers.append(dict(volume=vol, material=material, thickness=z, hu=x / 2, hv=y / 2,
                           du=p[0] - p0[0], dv=p[1] - p0[1], dw=p[2] - p0[2]))
    return layers


def recorded_x0(recording, densities):
    """{material: Geant4 X0 [mm]} from a material recording, matching steps by density."""
    import numpy as np
    import uproot
    a = uproot.open(str(recording))["material_tracks"].arrays(["mat_rho", "mat_X0"], library="np")
    rho = np.concatenate(a["mat_rho"]) / hm.G_CM3
    x0 = np.concatenate(a["mat_X0"])
    out = {}
    for name, d in densities.items():
        sel = np.abs(rho / d - 1) < hm.DENSITY_TOL
        if sel.any():
            out[name] = float(np.median(x0[sel]))
    return out


def build(descPath, geometryJson, recording):
    desc = read_description(descPath)
    sensors = [s["name"] for s in json.load(open(geometryJson))["sensors"]]
    layers = {n: sensor_layers(desc, n) for n in sensors}
    used = sorted({l["material"] for ls in layers.values() for l in ls})
    dens = {m: desc["materials"][m] for m in used}
    # densities must identify the materials uniquely
    for a in used:
        for b in used:
            if a < b and abs(dens[a] / dens[b] - 1) < 2 * hm.DENSITY_TOL:
                raise ValueError(f"materials {a} and {b} have the same density: cannot tell them apart in Geant4 steps")
    x0 = recorded_x0(recording, dens)
    order = sorted(used, key=lambda m: (m != "Silicon", m))  # Silicon is bit 1
    materials = {m: dict(density_g_cm3=dens[m], X0_mm=x0.get(m), bit=1 << i) for i, m in enumerate(order)}
    return dict(description=str(descPath), materials=materials, sensors=layers)


# ------------------------------------------------------------------------------------------------ evaluation
def evaluate(expect, sensorName, u, v):
    """Expected normal-incidence X/X0 at local points (u, v) of one sensor (numpy arrays).
    Returns (total, {material: X/X0}, region bitmask, distance to the nearest footprint edge [mm])."""
    import numpy as np
    u, v = np.asarray(u, float), np.asarray(v, float)
    total = np.zeros_like(u)
    per = {m: np.zeros_like(u) for m in expect["materials"]}
    region = np.zeros(u.shape, np.int32)
    edge = np.full(u.shape, np.inf)
    for l in expect["sensors"][sensorName]:
        m = expect["materials"][l["material"]]
        if m["X0_mm"] is None:
            raise ValueError(f"no Geant4 X0 for {l['material']} (not in the recording)")
        du, dv = np.abs(u - l["du"]), np.abs(v - l["dv"])
        inside = (du <= l["hu"]) & (dv <= l["hv"])
        t = l["thickness"] / m["X0_mm"]
        total += np.where(inside, t, 0.0)
        per[l["material"]] += np.where(inside, t, 0.0)
        region |= np.where(inside, m["bit"], 0).astype(np.int32)
        # distance to this footprint's boundary (inside or outside), along u and v
        d = np.minimum(np.abs(du - l["hu"]), np.abs(dv - l["hv"]))
        near = np.where((du <= l["hu"] + 5) & (dv <= l["hv"] + 5), d, np.inf)
        edge = np.minimum(edge, near)
    return total, per, region, edge


def region_name(expect, bits):
    names = [m for m, d in sorted(expect["materials"].items(), key=lambda kv: kv[1]["bit"]) if bits & d["bit"]]
    return "+".join(names) if names else "none"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lcdd", required=True, help="LCDD (or GDML) detector description")
    ap.add_argument("--geometry", required=True, help="hps-acts geometry JSON (sensor names)")
    ap.add_argument("--recording", required=True, help="Geant4 material recording of the same detector (for X0)")
    ap.add_argument("-o", "--output", required=True)
    a = ap.parse_args()
    e = build(a.lcdd, a.geometry, a.recording)
    json.dump(e, open(a.output, "w"), indent=1)
    print(f"{a.output}: {len(e['sensors'])} sensors; materials:")
    for m, d in e["materials"].items():
        x0 = f"{d['X0_mm']:.2f} mm" if d["X0_mm"] else "not in the recording"
        print(f"  {m:<14} {d['density_g_cm3']:7.4f} g/cm3  X0 {x0}  bit {d['bit']}")
    seen = {}
    for n, ls in e["sensors"].items():
        key = tuple((l["material"], round(l["thickness"], 4), round(2 * l["hu"], 3), round(2 * l["hv"], 3),
                     round(l["du"], 3), round(l["dv"], 3)) for l in ls)
        seen.setdefault(key, []).append(re.sub(r"module_|_halfmodule|_sensor0", "", n))
    for key, names in seen.items():
        print(f"  {len(names):2d} sensors ({', '.join(names[:4])}{', ...' if len(names) > 4 else ''}):")
        for m, t, w, h, du, dv in key:
            print(f"      {m:<14} t {t:.4f} mm  {w:.3f} x {h:.3f} mm  offset ({du:+.3f}, {dv:+.3f})")


if __name__ == "__main__":
    main()
