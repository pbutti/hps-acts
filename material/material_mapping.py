#!/usr/bin/env python3
"""ACTS material mapping of a Geant4 material recording onto the hps-acts sensor surfaces (actso2-style).

  1. filter: keep the recorded steps that belong to a sensor (its silicon, or within --max-distance of a silicon
     step of the same ray; hps_material.filterMaterialTracks). Material elsewhere (target, support plates, flange,
     hodoscope, ECal) stays out of the tracking-geometry map.
  2. map: RootMaterialTrackReader -> MaterialMapping (MaterialMapper with IntersectionMaterialAssigner and
     BinnedSurfaceMaterialAccumulator over the 40 sensor surfaces). The sensors carry homogeneous material, so
     the result is one averaged slab per sensor.
  3. write: <out>_map.json (TrackingGeometryMaterialJsonConverter; load it with
     hps_material.buildTrackingGeometry(..., sensorMaterial="mapped", materialMap=...)), and the mapped /
     unmapped material tracks <out>_mapped.root / <out>_unmapped.root.

usage: material_mapping.py --geometry HPS_..._geometry.json -i geant4_material_tracks.root -o material
"""
import argparse
from pathlib import Path

import acts
import acts.examples
from acts import BinnedSurfaceMaterialAccumulator, IntersectionMaterialAssigner, MaterialMapper
from acts.examples import MaterialMapping, Sequencer
from acts.examples.root import RootMaterialTrackReader, RootMaterialTrackWriter
from acts.json import TrackingGeometryMaterialJsonConverter

import hps_material as hm


def runMaterialMapping(surfaces, inputFile, outputFileBase, events=None, collection="material_tracks",
                       loglevel=acts.logging.INFO):
    s = Sequencer(numThreads=1, events=events) if events else Sequencer(numThreads=1)
    s.addReader(RootMaterialTrackReader(
        level=loglevel, outputMaterialTracks=collection, treeName=collection, fileList=[str(inputFile)],
        readCachedSurfaceInformation=False))

    assignerCfg = IntersectionMaterialAssigner.Config()
    assignerCfg.surfaces = surfaces
    accumulatorCfg = BinnedSurfaceMaterialAccumulator.Config()
    accumulatorCfg.materialSurfaces = surfaces
    mapperCfg = MaterialMapper.Config()
    mapperCfg.assignmentFinder = IntersectionMaterialAssigner(assignerCfg, loglevel)
    mapperCfg.surfaceMaterialAccumulator = BinnedSurfaceMaterialAccumulator(accumulatorCfg, loglevel)

    mappingCfg = MaterialMapping.Config()
    mappingCfg.materialMapper = MaterialMapper(mapperCfg, loglevel)
    mappingCfg.inputMaterialTracks = collection
    mappingCfg.mappedMaterialTracks = collection + "_mapped"
    mappingCfg.unmappedMaterialTracks = collection + "_unmapped"
    mapping = MaterialMapping(mappingCfg, loglevel)
    s.addAlgorithm(mapping)
    for kind in ("mapped", "unmapped"):
        s.addWriter(RootMaterialTrackWriter(
            level=loglevel, inputMaterialTracks=f"{collection}_{kind}", treeName=collection,
            filePath=f"{outputFileBase}_{kind}.root", storeSurface=True, storeVolume=False))
    return s, mapping


def mapMaterial(geometryJson, inputFile, outputFileBase, maxDistance=hm.ASSOCIATION_DISTANCE, events=None,
                loglevel=acts.logging.INFO):
    """Filter + map + write. Returns the path of the material map."""
    geo = hm.buildTrackingGeometry(geometryJson)  # silicon on the sensors: any material marks a mapping surface
    surfaces = geo.trackingGeometry.extractMaterialSurfaces()
    if len(surfaces) != len(geo.sensors):
        raise RuntimeError(f"{len(surfaces)} material surfaces for {len(geo.sensors)} sensors")
    filtered = f"{outputFileBase}_filtered_tracks.root"
    rays, nIn, nKept = hm.filterMaterialTracks(inputFile, filtered, maxDistance=maxDistance)
    print(f"filter: {rays} rays, {nKept} of {nIn} recorded steps within {maxDistance} mm of sensor silicon")
    s, mapping = runMaterialMapping(surfaces, filtered, outputFileBase, events=events, loglevel=loglevel)
    s.run()
    mapFile = f"{outputFileBase}_map.json"
    TrackingGeometryMaterialJsonConverter().toFile(mapping.material, mapFile)
    print(f"material map: {mapFile}")
    return mapFile


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--geometry", required=True, help="hps-acts geometry JSON")
    p.add_argument("-i", "--input", required=True, help="material_recording.py output")
    p.add_argument("-o", "--output", default="material", help="output file base name")
    p.add_argument("-n", "--events", type=int, default=None, help="events to map (default: all)")
    p.add_argument("--max-distance", type=float, default=hm.ASSOCIATION_DISTANCE,
                   help="step-to-silicon association distance [mm] (default %(default)s)")
    a = p.parse_args()
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    mapMaterial(a.geometry, a.input, a.output, maxDistance=a.max_distance, events=a.events)


if __name__ == "__main__":
    main()
