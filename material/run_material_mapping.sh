#!/usr/bin/env bash
# HPS material mapping + validation chain for one detector, with the ACTS Geant4 bindings (actso2-style):
#   LCDD -> GDML (lcdd_to_gdml.py, tracking frame)
#   -> Geant4 material recording, mapping sample and independent validation sample (material_recording.py)
#   -> ACTS material mapping onto the hps-acts sensor surfaces (material_mapping.py) -> <det>_map.json
#   -> ACTS navigator material for sensorMaterial "silicon" and "mapped" (material_validation.py)
#   -> ray-by-ray comparison with Geant4 and the hps-java model, with checks (material_compare.py --check)
#   -> per-sensor material: expectation from the LCDD (sensor_material_expectation.py), an independent sample of
#      rays aimed at each sensor (--sensor-rays), per-crossing Geant4 / tracking / expectation with checks
#      (material_maps.py --check) on it and on the target-ray validation sample
#   -> plots (if `root` is available): plots/module_beamview_{sensor_rays,target_rays}.pdf (+ PNGs) from
#      macros/hps_module_beamview.C, plots/global_{silicon,mapped}/ from macros/hps_Mat_map.C (the ACTS
#      Mat_map.C with HPS ranges) against the sensor-associated Geant4 copy g4_val_svt.root
# usage: run_material_mapping.sh <detector> <lcdd> <geometry.json> <outdir> [events=20] [tracks/event=1000]
#                                [sensor-ray events=5] [sensor-ray tracks/event/sensor=1000]
# HPSACTS_LCDD_SHA256: if set, the LCDD must have this sha256 (fixed-geometry reproducibility tests).
# Needs an ACTS with the Geant4 plugin/examples (acts.examples.geant4) and the hpsacts module on PYTHONPATH.
# Prints "HPSACTS_SKIP" and exits 0 if an input or acts.examples.geant4 is missing (CTest marks the test skipped);
# fails if the hpsacts module does not import.
set -euo pipefail
det=$1; lcdd=$2; geom=$3; out=$4; events=${5:-20}; tracks=${6:-1000}; sevents=${7:-5}; stracks=${8:-1000}
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONPATH="$here${PYTHONPATH:+:$PYTHONPATH}"
for f in "$lcdd" "$geom"; do
  if [ ! -f "$f" ]; then echo "HPSACTS_SKIP: $f not found"; exit 0; fi
done
lcdd=$(realpath "$lcdd"); geom=$(realpath "$geom")  # the chain runs inside $out: relative inputs must survive the cd
if [ -n "${HPSACTS_LCDD_SHA256:-}" ]; then
  sha=$(sha256sum "$lcdd" | cut -d' ' -f1)
  if [ "$sha" != "$HPSACTS_LCDD_SHA256" ]; then
    echo "FAILED: $lcdd has sha256 $sha, expected $HPSACTS_LCDD_SHA256 (the fixed test geometry changed)"; exit 1
  fi
fi
if ! err=$(python3 -c "import acts.examples.geant4" 2>&1); then
  echo "HPSACTS_SKIP: acts.examples.geant4 not importable (ACTS built without Geant4?): ${err##*$'\n'}"; exit 0
fi
if ! err=$(python3 -c "import hpsacts" 2>&1); then  # a broken or missing hps-acts module is an error, not a skip
  echo "FAILED: import hpsacts: ${err##*$'\n'}"; exit 1
fi
mkdir -p "$out"
cd "$out"
step() { local log=$1; shift; "$@" > "$log" 2>&1 || { tail -30 "$log"; echo "FAILED: $*"; exit 1; }; }

python3 "$here/lcdd_to_gdml.py" "$lcdd" "$det.gdml"
step rec_map.log python3 "$here/material_recording.py" -i "$det.gdml" -o g4_map.root -n "$events" -t "$tracks" --seed 228
step rec_val.log python3 "$here/material_recording.py" -i "$det.gdml" -o g4_val.root -n "$events" -t "$tracks" --seed 229
step mapping.log python3 "$here/material_mapping.py" --geometry "$geom" -i g4_map.root -o "$det"
grep "^filter:" mapping.log
step val_si.log python3 "$here/material_validation.py" --geometry "$geom" -o acts_silicon -n "$events" -t "$tracks" --seed 229
step val_map.log python3 "$here/material_validation.py" --geometry "$geom" -o acts_mapped -n "$events" -t "$tracks" \
  --seed 229 --sensor-material mapped --map "${det}_map.json"
python3 "$here/material_compare.py" --geometry "$geom" --g4 g4_val.root --acts-silicon acts_silicon_propagated.root \
  --acts-mapped acts_mapped_propagated.root --json "compare_$det.json" --check | tee "compare_$det.txt"

# ------------------------------------------------------------------ per-sensor material (expectation, maps, checks)
step expect.log python3 "$here/sensor_material_expectation.py" --lcdd "$lcdd" --geometry "$geom" --recording g4_val.root \
  -o expect.json
cat expect.log
srays=(-n "$sevents" -t "$stracks" --seed 230 --sensor-rays)
step rec_ill.log python3 "$here/material_recording.py" -i "$det.gdml" -o g4_ill.root "${srays[@]}" --geometry "$geom"
step val_ill_si.log python3 "$here/material_validation.py" --geometry "$geom" -o acts_ill_silicon "${srays[@]}"
step val_ill_map.log python3 "$here/material_validation.py" --geometry "$geom" -o acts_ill_mapped "${srays[@]}" \
  --sensor-material mapped --map "${det}_map.json"
python3 "$here/material_maps.py" --geometry "$geom" --g4 g4_ill.root --acts-silicon acts_ill_silicon_propagated.root \
  --acts-mapped acts_ill_mapped_propagated.root --expectation expect.json -o maps_sensor_rays --min-coverage 0.9 \
  --check | tee maps_sensor_rays.txt
python3 "$here/material_maps.py" --geometry "$geom" --g4 g4_val.root --acts-silicon acts_silicon_propagated.root \
  --acts-mapped acts_mapped_propagated.root --expectation expect.json -o maps_target_rays --check \
  | tee maps_target_rays.txt

# ------------------------------------------------------------------ plots
if command -v root > /dev/null; then
  python3 -c "import hps_material as hm; hm.filterMaterialTracks('g4_val.root', 'g4_val_svt.root')"
  mkdir -p plots
  for s in sensor_rays target_rays; do
    step "bv_$s.log" root -l -b -q "$here/macros/hps_module_beamview.C(\"maps_$s.root\", \"plots/module_beamview_$s.pdf\", 1.0, 0.5, \"plots/module_beamview_$s\", \"$det, $s\")"
  done
  for m in silicon mapped; do
    step "global_$m.log" root -l -b -q "$here/macros/hps_Mat_map.C(\"acts_${m}_propagated.root\", \"g4_val_svt.root\", \"plots/global_$m\")"
  done
  echo "plots: $out/plots"
else
  echo "no root executable: plots skipped"
fi
echo "material map: $out/${det}_map.json"
