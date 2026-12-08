# hps-acts

C++/ACTS track reconstruction for the HPS experiment, ported from hps-java (Kalman/GBL tracking) and the ldmx-sw
ACTS tracking. Status, decisions and verified facts live in `../HPS_ACTS_MIGRATION_PLAN.md`; that file will move into
this repository.

## Requirements

- ACTS **v49.0.0** (Core + PluginJson). ACTS 49 requires **C++23**, so this project builds with C++23.
- LCIO, with the HPS patch (`patches/lcio-v02-23-02-lcsim-v3-compat.patch`) so it can read files written by
  hps-java/lcsim 4.5 directly.
- nlohmann_json ≥ 3.11, Eigen, Boost (from key4hep).

On EL9 with CVMFS, `env.sh` sets everything up: the key4hep 2026-04-08 release, then ACTS v49 from
`../acts-install-v49` (override with `HPSACTS_ACTS_DIR`), then the patched LCIO.

```bash
# ACTS v49.0.0 (once; about 4 minutes on 40 cores)
git clone --depth 1 --branch v49.0.0 https://github.com/acts-project/acts ../acts
source /cvmfs/sw.hsf.org/key4hep/setup.sh -r 2026-04-08
cmake -S ../acts -B ../acts-build -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCMAKE_CXX_STANDARD=23 \
      -DCMAKE_INSTALL_PREFIX=$PWD/../acts-install-v49 -DACTS_BUILD_PLUGIN_JSON=ON -DACTS_USE_SYSTEM_NLOHMANN_JSON=ON
ninja -C ../acts-build install

# hps-acts
source env.sh
cmake -S . -B build -G Ninja && ninja -C build
cd build && ctest --output-on-failure
```

## Contents

| Path | What |
|---|---|
| `src/hpsacts/HpsField.*` | HPS dipole field map → `Acts::InterpolatedBFieldMap` (detector frame) |
| `src/hpsacts/HpsGeometry.*` | SVT JSON (hps-java export, format 2) → ACTS **Gen3** (Blueprint) `TrackingGeometry` |
| `apps/geometry_check` | validates the Gen3 geometry: structure, transforms, bounds, material, and straight-line navigation against a brute-force ray/sensor intersection (run by `ctest`) |
| `apps/field_check` | field map vs lcsim samples |
| `apps/acts_smoke` | ACTS + LCIO link and propagation smoke test |
| `tools/export_geometry.sh` | runs the hps-java `SvtGeometryExportDriver` (needs the hps-java distribution jar) |
| `tools/check_geometry_export.py` | cross-checks the exported frames against hit local coordinates written by hps-java |
| `tools/lcio_dump.cxx`, `tools/lcsim_to_lcio2.py`, `tools/validate_conversion.py` | LCIO reading and conversion checks |
| `data/geometry/*_geometry.json` | exported SVT geometry for the 2021 detectors (test inputs) |

## Gen3 geometry layout

HPS detector frame (z along the beam, y up), in mm. A sensor is a `PlaneSurface` with local x = u (measured
coordinate), local y = v (along the strip), normal = w. Its bounds are the physical silicon box and it carries a
homogeneous silicon `MaterialSlab`. The silicon sensors are the only material inside the SVT box of the lcsim
geometry.

The top and bottom sensors of one hps layer sit at different z and interleave with the next layer. Stereo sensor
corners cross y = 0, so the detector cannot be split into a top and a bottom half. Each (layer, half), however, takes
its own z interval: the smallest gap is 0.89 mm, and the hps-java tests check this. The geometry is therefore one
`CuboidContainer` stacked along z: an upstream volume that contains the target, followed by 28 static layer volumes,
each holding 1 or 2 sensors.

## Not in the repository

These files are large or can be regenerated, so `.gitignore` excludes them:
- field maps `data/fieldmaps/*.dat`, from JeffersonLab hps-fieldmaps;
- `.slcio` files;
- the hit files `data/geometry/*_hits.jsonl`, which `tools/export_geometry.sh` regenerates.
