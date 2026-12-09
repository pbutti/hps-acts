#!/usr/bin/env python3
"""ACTS-side material of the hps-acts tracking geometry, for comparison with the Geant4 recording (actso2-style).

The same geantino rays as material_recording.py (same generator; same --seed gives identical rays) are
  * propagated with the ACTS Navigator + StraightLineStepper through the tracking geometry, collecting the material
    of every surface crossed (PropagationAlgorithm) -> <out>_propagated.root
  * intersected with the sensor surfaces (MaterialValidation + IntersectionMaterialAssigner) -> <out>_validation.root
Both are RootMaterialTrackWriter trees ("material_tracks", with sur_* surface branches); material_compare.py
compares them ray by ray with the Geant4 recording and with the hps-java material model.

--sensor-material silicon (default: the JSON silicon slabs, as hps-java) or mapped (with --map, the
material_mapping.py output). --sensor-rays: -t rays per event aimed at each sensor, as material_recording.py.

usage: material_validation.py --geometry HPS_..._geometry.json -o acts_silicon [--sensor-material mapped --map m.json]
"""
import argparse
from pathlib import Path

import acts
import acts.examples
from acts import IntersectionMaterialAssigner, MaterialValidator
from acts.examples import MaterialValidation, ParticleTrackParamExtractor, RandomNumbers, Sequencer
from acts.examples.root import RootMaterialTrackWriter

import hps_material as hm


def addMaterialValidation(s, geo, outputFileBase, tracksPerEvent=1000, seed=228, vertex=hm.TARGET_TRK,
                          phiRange=hm.PHI_RANGE, tanLambdaRange=hm.TANL_RANGE, collection="material_tracks",
                          loglevel=acts.logging.INFO, boxes=None):
    rnd = RandomNumbers(seed=seed)
    particles = hm.addRayGenerator(s, rnd, tracksPerEvent=tracksPerEvent, vertex=vertex, phiRange=phiRange,
                                   tanLambdaRange=tanLambdaRange, loglevel=loglevel, boxes=boxes)
    params = "params_" + particles
    s.addAlgorithm(ParticleTrackParamExtractor(level=loglevel, inputParticles=particles,
                                               outputTrackParameters=params))

    # navigator + straight line: the material a track model actually collects on the way
    tg = geo.trackingGeometry
    propagator = acts.examples.ConcretePropagator(
        acts.Propagator(acts.StraightLineStepper(), acts.Navigator(trackingGeometry=tg)))
    s.addAlgorithm(acts.examples.PropagationAlgorithm(
        level=loglevel, propagatorImpl=propagator, sterileLogger=True, inputTrackParameters=params,
        outputSummaryCollection="propagation_summary", outputMaterialCollection=collection + "_propagated",
        energyLoss=False, multipleScattering=False))
    s.addWriter(RootMaterialTrackWriter(
        level=loglevel, inputMaterialTracks=collection + "_propagated", treeName=collection,
        filePath=f"{outputFileBase}_propagated.root", storeSurface=True, storeVolume=True))

    # plain intersection with the sensor surfaces
    surfaces = tg.extractMaterialSurfaces()
    assignerCfg = IntersectionMaterialAssigner.Config()
    assignerCfg.surfaces = surfaces
    validatorCfg = MaterialValidator.Config()
    validatorCfg.materialAssigner = IntersectionMaterialAssigner(assignerCfg, loglevel)
    validationCfg = MaterialValidation.Config()
    validationCfg.inputTrackParameters = params
    validationCfg.materialValidator = MaterialValidator(validatorCfg, loglevel)
    validationCfg.outputMaterialTracks = collection + "_validation"
    s.addAlgorithm(MaterialValidation(validationCfg, loglevel))
    s.addWriter(RootMaterialTrackWriter(
        level=loglevel, inputMaterialTracks=collection + "_validation", treeName=collection,
        filePath=f"{outputFileBase}_validation.root", storeSurface=True, storeVolume=False))
    return s


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--geometry", required=True, help="hps-acts geometry JSON")
    p.add_argument("-o", "--output", default="acts_material", help="output file base name")
    p.add_argument("--sensor-material", choices=hm.SENSOR_MATERIAL_MODELS, default="silicon")
    p.add_argument("--map", default=None, help="material map (material_mapping.py) for --sensor-material mapped")
    p.add_argument("-n", "--events", type=int, default=100)
    p.add_argument("-t", "--tracks", type=int, default=1000, help="rays per event")
    p.add_argument("--seed", type=int, default=228, help="as in material_recording.py for identical rays")
    p.add_argument("--vertex", type=float, nargs=3, default=hm.TARGET_TRK, metavar=("X", "Y", "Z"))
    p.add_argument("--phi-range", type=float, nargs=2, default=hm.PHI_RANGE, metavar=("LO", "HI"))
    p.add_argument("--tanl-range", type=float, nargs=2, default=hm.TANL_RANGE, metavar=("LO", "HI"))
    p.add_argument("--sensor-rays", action="store_true", help="-t rays per event aimed at each sensor")
    a = p.parse_args()
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    geo = hm.buildTrackingGeometry(a.geometry, sensorMaterial=a.sensor_material, materialMap=a.map)
    boxes = [(ph, tl) for _, ph, tl in hm.sensorRayBoxes(geo, tuple(a.vertex))] if a.sensor_rays else None
    s = Sequencer(events=a.events, numThreads=1)
    addMaterialValidation(s, geo, a.output, tracksPerEvent=a.tracks, seed=a.seed, vertex=tuple(a.vertex),
                          phiRange=tuple(a.phi_range), tanLambdaRange=tuple(a.tanl_range), boxes=boxes)
    s.run()


if __name__ == "__main__":
    main()
