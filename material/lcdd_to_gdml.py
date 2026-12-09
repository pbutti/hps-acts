#!/usr/bin/env python3
"""LCDD (slic / lcsim detector description) -> plain GDML that Geant4's G4GDMLParser reads.

An LCDD file is a GDML document wrapped in <lcdd> with extra LCDD-only elements: <header>, <iddict>,
<sensitive_detectors>, <limits>, <regions>, <display>, <fields> at the top level, and per-volume children
<sdref>, <regionref>, <limitsref>, <visref> and per-physvol <physvolid>. This keeps the <gdml> element (define,
materials, solids, structure, setup) and drops the LCDD-only children; nothing in the geometry or the materials
is changed.

--frame tracking (default) wraps the LCDD world in a new top volume, rotated so that the Geant4 global frame is
the HPS tracking frame used by hps-acts: (x, y, z)_trk = (z, x, y)_det. --frame detector keeps the LCDD frame.

usage: lcdd_to_gdml.py input.lcdd output.gdml [--frame tracking|detector]
"""
import argparse
import xml.etree.ElementTree as ET

LCDD_ONLY = {"sdref", "regionref", "limitsref", "visref", "physvolid"}

# GDML physvol rotation placing the detector-frame world inside the tracking-frame world. G4GDMLReadStructure
# builds rot = Rz(z) Ry(y) Rx(x) (CLHEP rotateX/Y/Z left-multiply) and places the daughter with rot^-1, so the
# active rotation is (Rz Ry Rx)^-1; with (x, y, z) = (0, -90, -90) deg it is p_trk = R p_det,
# R = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]. Checked in tests/test_lcdd_to_gdml.py (matrix) and end to end by the
# material validation (Geant4 silicon steps lie on the hps-acts sensor surfaces, tracking frame).
TRACKING_ROTATION_DEG = (0.0, -90.0, -90.0)
WRAPPER = "hpsacts_tracking_world"


def strip_lcdd(gdml):
    """Remove LCDD-only elements in place; returns {tag: count}."""
    dropped = {}
    for parent in gdml.iter():
        for child in list(parent):
            if child.tag in LCDD_ONLY:
                parent.remove(child)
                dropped[child.tag] = dropped.get(child.tag, 0) + 1
    return dropped


def wrap_tracking_frame(gdml):
    """Wrap the world volume in a cube rotated into the tracking frame (in place). Returns the new world name."""
    setup = gdml.find("setup")
    world_ref = setup.find("world")
    old_world = world_ref.get("ref")
    structure = gdml.find("structure")
    solids = gdml.find("solids")
    vol = next(v for v in structure.findall("volume") if v.get("name") == old_world)
    solid_name = vol.find("solidref").get("ref")
    material = vol.find("materialref").get("ref")
    box = next(s for s in solids if s.get("name") == solid_name)
    if box.tag != "box":
        raise ValueError(f"world solid {solid_name} is a {box.tag}, expected a box")
    # Dimensions may be GDML expressions of <define> constants (the HPS LCDD uses world_x, ...); the sum of the
    # three full lengths, evaluated by the GDML reader in the world's own unit, bounds the rotated world.
    side = "+".join(f"({box.get(k)})" for k in ("x", "y", "z"))
    ET.SubElement(solids, "box", name=WRAPPER + "_box", x=side, y=side, z=side, lunit=box.get("lunit", "mm"))
    wrapper = ET.SubElement(structure, "volume", name=WRAPPER)
    ET.SubElement(wrapper, "materialref", ref=material)
    ET.SubElement(wrapper, "solidref", ref=WRAPPER + "_box")
    pv = ET.SubElement(wrapper, "physvol", name=old_world + "_in_tracking_frame")
    ET.SubElement(pv, "volumeref", ref=old_world)
    ET.SubElement(pv, "position", name=WRAPPER + "_pos", x="0", y="0", z="0", unit="mm")
    rx, ry, rz = TRACKING_ROTATION_DEG
    ET.SubElement(pv, "rotation", name=WRAPPER + "_rot", x=repr(rx), y=repr(ry), z=repr(rz), unit="deg")
    world_ref.set("ref", WRAPPER)
    return WRAPPER


def convert(lcdd_path, gdml_path, frame="tracking"):
    root = ET.parse(lcdd_path).getroot()
    gdml = root if root.tag == "gdml" else root.find("gdml")
    if gdml is None:
        raise ValueError("no <gdml> element in " + lcdd_path)
    dropped = strip_lcdd(gdml)
    if frame == "tracking":
        wrap_tracking_frame(gdml)
    elif frame != "detector":
        raise ValueError("frame must be 'tracking' or 'detector'")
    gdml.set("xmlns:xsi", "http://www.w3.org/2001/XMLSchema-instance")
    gdml.set("xsi:noNamespaceSchemaLocation",
             "http://service-spi.web.cern.ch/service-spi/app/releases/GDML/schema/gdml.xsd")
    ET.ElementTree(gdml).write(gdml_path, encoding="UTF-8", xml_declaration=True)
    kept = {t: len(gdml.findall(".//" + t)) for t in ("material", "volume", "physvol")}
    return kept, dropped


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("lcdd")
    ap.add_argument("gdml")
    ap.add_argument("--frame", choices=["tracking", "detector"], default="tracking")
    a = ap.parse_args()
    kept, dropped = convert(a.lcdd, a.gdml, a.frame)
    print(f"{a.gdml} ({a.frame} frame): kept {kept}; dropped LCDD-only elements {dropped}")


if __name__ == "__main__":
    main()
