#!/usr/bin/env python3
"""Geant4 material recording of the HPS detector with the ACTS Geant4 bindings (actso2-style).

Geantinos are shot from the target through a GDML description of the detector (made from the lcsim LCDD with
lcdd_to_gdml.py, tracking frame) by acts.examples.geant4.Geant4MaterialRecording; every Geant4 step in a material
is written with RootMaterialTrackWriter (tree "material_tracks", ACTS material-track format) for
material_mapping.py and material_validation.py.

The GDML must be in the HPS tracking frame (lcdd_to_gdml.py --frame tracking, the default), the frame of the
hps-acts tracking geometry: x along the beam, B along z. The ACTS particle generator then uses the HPS angles
directly: phi is the azimuth in the bend plane and eta = asinh(tan(lambda)).

usage: material_recording.py -i detector.gdml -o geant4_material_tracks.root [-n events] [-t tracks/event]
"""
import argparse

import acts
import acts.examples
import acts.examples.geant4
from acts.examples import RandomNumbers
from acts.examples.root import RootMaterialTrackWriter

import hps_material as hm


def addMaterialRecording(s, detector, tracksPerEvent=1000, vertex=hm.TARGET_TRK, phiRange=hm.PHI_RANGE,
                         tanLambdaRange=hm.TANL_RANGE, seed=228, outputFile="geant4_material_tracks.root",
                         collection="material_tracks", excludeMaterials=hm.EXCLUDE_MATERIALS,
                         loglevel=acts.logging.INFO):
    rnd = RandomNumbers(seed=seed)
    particles = hm.addRayGenerator(s, rnd, tracksPerEvent=tracksPerEvent, vertex=vertex, phiRange=phiRange,
                                   tanLambdaRange=tanLambdaRange, loglevel=loglevel)
    s.addAlgorithm(acts.examples.geant4.Geant4MaterialRecording(
        level=loglevel,
        detector=detector,
        randomNumbers=rnd,
        inputParticles=particles,
        outputMaterialTracks=collection,
        # exact Geant4 material names; the HPS LCDD vacua are Vacuum, WorldMaterial, TrackingMaterial
        excludeMaterials=list(excludeMaterials),
        recordElementFractions=False,
    ))

    s.addWriter(RootMaterialTrackWriter(
        level=loglevel,
        prePostStep=True,
        recalculateTotals=True,
        inputMaterialTracks=collection,
        treeName=collection,
        filePath=str(outputFile),
    ))
    return s


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", required=True, help="GDML file, tracking frame (lcdd_to_gdml.py)")
    p.add_argument("-o", "--output", default="geant4_material_tracks.root")
    p.add_argument("-n", "--events", type=int, default=100)
    p.add_argument("-t", "--tracks", type=int, default=1000, help="geantinos per event")
    p.add_argument("--vertex", type=float, nargs=3, default=hm.TARGET_TRK, metavar=("X", "Y", "Z"),
                   help="tracking frame, mm (default %(default)s)")
    p.add_argument("--phi-range", type=float, nargs=2, default=hm.PHI_RANGE, metavar=("LO", "HI"), help="rad")
    p.add_argument("--tanl-range", type=float, nargs=2, default=hm.TANL_RANGE, metavar=("LO", "HI"))
    p.add_argument("--seed", type=int, default=228)
    a = p.parse_args()

    detector = acts.examples.geant4.GdmlDetector(path=a.input)
    s = acts.examples.Sequencer(events=a.events, numThreads=1)
    addMaterialRecording(s, detector, tracksPerEvent=a.tracks, vertex=tuple(a.vertex),
                         phiRange=tuple(a.phi_range), tanLambdaRange=tuple(a.tanl_range), seed=a.seed,
                         outputFile=a.output)
    s.run()


if __name__ == "__main__":
    main()
