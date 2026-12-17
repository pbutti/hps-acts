# hps-acts

C++/ACTS track reconstruction for the HPS experiment, ported from hps-java (Kalman/GBL tracking) and the ldmx-sw
ACTS tracking. Status, decisions and verified facts live in `../HPS_ACTS_MIGRATION_PLAN.md`; that file will move into
this repository.

## Requirements

- ACTS **v49.0.0** (Core + PluginJson). ACTS 49 requires **C++23**, so this project builds with C++23.
- LCIO, with the HPS patch (`patches/lcio-v02-23-02-lcsim-v3-compat.patch`) so it can read files written by
  hps-java/lcsim 4.5 directly. It also keeps the field hps-java stores in every TrackState (bLocal):
  `dynamic_cast<const IMPL::TrackStateImpl*>(trackState)->getBLocal()`.
- nlohmann_json ≥ 3.11, Eigen, Boost, Python 3 (from LCG_110).

On EL9 with CVMFS, `env.sh` sets everything up: the LCG_110 view (x86_64-el9-gcc14-opt), then ACTS v49 with Python
bindings and Examples from `../acts-install-v49-lcg110` (override with `HPSACTS_ACTS_DIR`), then the patched LCIO
from `../LCIO/install-lcg110` (override with `HPSACTS_LCIO_DIR`). `env-key4hep.sh` is the older key4hep 2026-04-08 setup, kept as a fallback.

```bash
# ACTS v49.0.0 (once)
git clone --depth 1 --branch v49.0.0 https://github.com/acts-project/acts ../acts
source /cvmfs/sft.cern.ch/lcg/views/LCG_110/x86_64-el9-gcc14-opt/setup.sh
cmake -S ../acts -B ../acts-build-lcg110 -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCMAKE_CXX_STANDARD=23 \
      -DCMAKE_INSTALL_PREFIX=$PWD/../acts-install-v49-lcg110 -DACTS_BUILD_PLUGIN_JSON=ON \
      -DACTS_USE_SYSTEM_NLOHMANN_JSON=ON -DACTS_BUILD_EXAMPLES=ON -DACTS_BUILD_PYTHON_BINDINGS=ON
ninja -C ../acts-build-lcg110 install

# HPS-patched LCIO (once): branch hps-lcsim-compat of github.com/pbutti/LCIO
# (= v02-23-02 + patches/lcio-v02-23-02-lcsim-v3-compat.patch)
git clone --branch hps-lcsim-compat https://github.com/pbutti/LCIO ../LCIO
cmake -S ../LCIO -B ../LCIO/build-lcg110 -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCMAKE_CXX_STANDARD=20 \
      -DCMAKE_INSTALL_PREFIX=$PWD/../LCIO/install-lcg110 -DBUILD_ROOTDICT=ON -DBUILD_LCIO_EXAMPLES=ON -DINSTALL_JAR=OFF
ninja -C ../LCIO/build-lcg110 install

# hps-acts
source env.sh
cmake -S . -B build-lcg110 -G Ninja && ninja -C build-lcg110
ctest --test-dir build-lcg110 --output-on-failure
```

## Contents

| Path | What |
|---|---|
| `src/hpsacts/HpsFrame.h` | detector ↔ HPS tracking frame: `Frame`, `detToTracking()` (the rotation R) |
| `src/hpsacts/HpsField.*` | HPS dipole field map → `Acts::InterpolatedBFieldMap` (tracking frame by default, detector frame optional) |
| `src/hpsacts/HpsGeometry.*` | SVT JSON (hps-java export, format 2) → ACTS **Gen3** (Blueprint) `TrackingGeometry` |
| `apps/geometry_check` | validates the Gen3 geometry in either frame (`--frame tracking\|detector`): structure, transforms, bounds, material, volume layout and geometry-id ordering, and straight-line navigation against a brute-force ray/sensor intersection; writes the sensor_id ↔ geometry_id map (run by `ctest`) |
| `apps/frame_check` | tracking-frame build == R × detector-frame build, sensor by sensor, volume by volume and along rays (run by `ctest`) |
| `apps/field_check` | field map: grid nodes, tracking frame == R·B_det(Rᵀx), B_z on the plateau, lcsim samples (run by `ctest`, skipped if the map is missing) |
| `apps/acts_smoke` | ACTS + LCIO link and propagation smoke test |
| `tools/export_geometry.sh` | runs the hps-java `SvtGeometryExportDriver` (needs the hps-java distribution jar) |
| `tools/check_geometry_export.py` | cross-checks the exported frames against hit local coordinates written by hps-java |
| `tools/lcio_dump.cxx`, `tools/lcsim_to_lcio2.py`, `tools/validate_conversion.py` | LCIO reading and conversion checks |
| `tools/lcsim_trackstate_reference.sh`, `tools/lcsim_reference/` | dumps every Track/TrackState as lcsim reads it; reference for the `lcio_trackstates` test of the patched C++ LCIO reader (`ctest -L lcio`) |
| `algorithms/` (`hpsacts_algorithms`) | ACTS Examples algorithms run by the Sequencer (`HpsEventCounterAlgorithm` so far) |
| `python/` | `hpsacts` Python module (geometry, field, algorithms as ACTS Python objects) and its smoke test (`ctest -L python`) |
| `mapping/` (`hpsacts_mapping`) | LCIO strip clusters → ACTS measurements: cellID decoding (`HpsCellId`), hps sensor id → surface (`HpsSensorLookup`), cluster → (geometry id, loc0, var(loc0)) with on-plane and bounds checks (`HpsMeasurementMapper`), LCIO cluster/track reading (`HpsLcioClusters`) |
| `mapping/mapper_check` | maps every strip cluster of a `.slcio` file onto the exported geometry (or, with `--tracking-geometry`, the ACTS geometry) and checks that the clusters of the hps-java tracks are all mapped |
| `tests/` | Boost.Test unit tests of the mapper: cellID decoding, synthetic clusters, the v10-dev hits `.jsonl` and `.slcio` (`ctest -L mapper`; the data tests are skipped when the inputs are missing) |
| `data/geometry/*_geometry.json` | exported SVT geometry for the 2021 detectors (test inputs) |

## Frames

Everything ACTS sees is in the **HPS tracking frame** (as in hps-java `CoordinateTransformations` and ldmx-sw):
x_trk = z_det (beam), y_trk = x_det (bend plane), z_trk = y_det (up), i.e. x_trk = R x_det with
R = [[0,0,1],[1,0,0],[0,1,0]] = `hpsacts::detToTracking()`. The dipole field then points along −z (B_z ≈ −0.85 T on
the plateau), which is what ACTS's solenoid-style code assumes. The geometry JSON, the field map and the lcsim/LCIO
data are in the detector frame (z along the beam, y up); R is applied once, when the geometry or field is built.
Input positions x and covariances C from LCIO must be rotated with the same R (x → R x, C → R C Rᵀ).
`BuildOptions::frame` and `FieldMapConfig::frame` select the detector frame instead, for comparisons and debugging.

## Gen3 geometry layout

Units are mm. A sensor is a `PlaneSurface` with local x = u (measured coordinate), local y = v (along the strip),
normal = w. Its bounds are the physical silicon box and it carries a homogeneous silicon `MaterialSlab`. These
sensor-local quantities do not depend on the global frame. The silicon sensors are the only material inside the SVT
box of the lcsim geometry.

The geometry is one `CuboidContainer` stacked along the beam axis (x in the tracking frame, z in the detector frame):

- volume 1, `Upstream`: from beam coordinate −50 mm (`BuildOptions::upstreamStart`) to the first module layer; it
  contains the target;
- volumes 2–8, `L1`…`L7`: one per **module layer** (sensor layers 2k−1 and 2k of the JSON, top and bottom, hole and
  slot modules), 4 sensors in L1–L4 and 8 in L5–L7. Each volume starts as its sensors ± `envelopeBeam` (default
  5 mm); the stack then extends neighbouring volumes to meet halfway across each gap, so they are contiguous;
- all volumes share one transverse window (the sensors ± `envelopeTransverse`, default 5 mm), and the world adds
  `worldEnvelope` (10 mm).

Top and bottom must share a volume: per (layer, half) volumes overlap along the beam with the v10-dev alignment, and
stereo sensor corners cross y_det = 0. The smallest gap between module layers is 24.6 mm (v10-dev) and 25.7 mm
(Pass2FEE); the builder refuses envelopes larger than half the smallest gap.

Inside a volume the sensitive surfaces are numbered in the order (top first, sensor layer, module), so the geometry
ids are stable and do not depend on the frame: in L1–L4 sensitive 1–2 are top and 3–4 bottom, in L5–L7 1–4 top
and 5–8 bottom. `HpsTrackingGeometry` has lookups by geometry id and by hps sensor id (`findBySensorId`), and
`geometry_check ... idmap.json` writes the full map (`data/geometry/*_acts_ids.json`).

## Python chain (ACTS Examples Sequencer)

The `hpsacts` Python module steers the stock ACTS Examples `Sequencer` (from the ACTS install, not recompiled)
with HPS objects and algorithms compiled against that install:

- `python/` (`hpsacts_python` → `<build>/python/hpsacts/_hpsacts*.so` + `__init__.py`): the geometry builder
  (`buildTrackingGeometry(json, BuildOptions(frame=..., envelopeBeam=...), level)` → `HpsTrackingGeometry`,
  whose `.trackingGeometry` is an `acts.TrackingGeometry`; `findBySensorId`, `findByGeometryId`, `sensors`), the
  field builder (`loadFieldMap(FieldMapConfig(file, frame=...))` → `acts.MagneticFieldProvider`), and the
  algorithms;
- `algorithms/` (`hpsacts_algorithms`): the ACTS Examples algorithms (`ActsExamples::IAlgorithm`); for now the
  trivial `HpsEventCounterAlgorithm`, bound with `ACTS_PYTHON_DECLARE_ALGORITHM`'s machinery.

It is built when Python, `libActsExamplesFramework` and `libActsPythonUtilities` are found (option
`HPSACTS_BUILD_PYTHON`, ACTS built with `-DACTS_BUILD_EXAMPLES=ON -DACTS_BUILD_PYTHON_BINDINGS=ON`). pybind11 is
fetched at configure time into `<build>/_deps` and **must be the version the ACTS bindings were built with**
(v3.0.1 for ACTS v49; `HPSACTS_PYBIND11_VERSION`), otherwise the module cannot exchange objects with `acts`. To
configure offline, reuse ACTS's checkout: `-DFETCHCONTENT_SOURCE_DIR_PYBIND11=../acts-build-lcg110/_deps/pybind11-src`.

```bash
source env.sh                       # PYTHONPATH gets $HPSACTS_BUILD_DIR/python (default build-lcg110)
cmake -S . -B build-lcg110 -G Ninja && cmake --build build-lcg110 -j16
ctest --test-dir build-lcg110 -L python --output-on-failure   # python/tests/smoke_sequencer.py
# another build dir: HPSACTS_BUILD_DIR=$PWD/build-py source env.sh
```

```python
import acts, acts.examples, hpsacts
geo = hpsacts.buildTrackingGeometry("data/geometry/HPS_Run2021Pass2FEE_geometry.json")  # tracking frame
field = hpsacts.loadFieldMap(hpsacts.FieldMapConfig("data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat"))
s = acts.examples.Sequencer(events=10, numThreads=1)
s.addAlgorithm(hpsacts.HpsEventCounterAlgorithm(hpsacts.HpsEventCounterAlgorithm.Config(), acts.logging.INFO))
s.run()
# geo.trackingGeometry and field go directly to acts.examples, e.g. makeKalmanFitterFunction(geo.trackingGeometry, field, ...)
```

Notes: import `acts` before `hpsacts` (the package does it); keep using the same env (LCG_110 libstdc++). The
`acts.TrackingGeometry` returned by `.trackingGeometry` keeps the whole `HpsTrackingGeometry` (and thus the sensor
elements its surfaces point to) alive, so it can be used after the `HpsTrackingGeometry` is dropped.

## Not in the repository

These files are large or can be regenerated, so `.gitignore` excludes them:
- field maps `data/fieldmaps/*.dat`, from JeffersonLab hps-fieldmaps;
- `.slcio` files;
- the hit files `data/geometry/*_hits.jsonl`, which `tools/export_geometry.sh` regenerates;
- the files of the unreleased detector `HPS_Run2021Pass1_v10-dev_14272` (`data/geometry/*v10-dev*`). The tests
  that use them are added or run only when the files are present locally.
