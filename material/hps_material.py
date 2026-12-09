"""Shared settings and helpers of the HPS material workflow (material_recording / _mapping / _validation.py).

Everything is in the HPS tracking frame (x along the beam, y = x_det, z = y_det; B along z), the frame of the
hps-acts tracking geometry and of the GDML written by lcdd_to_gdml.py.

Sensor material model: the configuration parameter ``sensorMaterial`` of buildTrackingGeometry() here:
  "silicon" (default)  the geometry JSON's own sensor slabs (silicon only), as in the hps-java tracking
                       (X/X0 = thickness / X0(Si) / |cos(incidence)|). Nothing is added to the geometry.
  "mapped"             the ACTS material map made by material_mapping.py from the Geant4 recording: each sensor
                       carries, as a homogeneous slab, all the material Geant4 finds within ASSOCIATION_DISTANCE of
                       its silicon (silicon plus the module carbon fibre, Kapton, epoxy, ...). Off by default
                       until the tracking is under control.
"""
import math

# Geantino source, tracking frame [mm]: the v10-dev beam spot used by the earlier standalone study.
TARGET_TRK = (-1.1, 0.0, 0.0)
# Ray directions: bend-plane azimuth [rad] and tan(lambda); covers the SVT acceptance with margin.
PHI_RANGE = (-0.25, 0.25)
TANL_RANGE = (-0.08, 0.08)
# Geant4 materials not recorded (exact names in the HPS LCDD; all are vacuum, density <= 1e-8 g/cm3)
EXCLUDE_MATERIALS = ("Vacuum", "WorldMaterial", "TrackingMaterial", "G4_Galactic")
# A recorded step belongs to a sensor if it lies within this distance [mm] of a silicon step of the same ray.
# v10-dev, rays crossing >= 10 sensors: all module material is within 2 mm of the silicon; the next material
# (support plates, flange, hodoscope, ECal) is >= 20 mm away.
ASSOCIATION_DISTANCE = 10.0
# Identification of the sensor silicon among the recorded steps: radiation length [mm] and tolerance.
SILICON_X0 = 93.66
SILICON_X0_TOL = 0.5

SENSOR_MATERIAL_MODELS = ("silicon", "mapped")

# mat_rho in the ACTS material tracks is in ACTS native units (GeV / mm^3): 1 g/cm3 = 5.60958865e20 GeV/mm3
G_CM3 = 5.60958865e20
# Geant4 steps are identified as a material of the LCDD by density (g/cm3), within this relative tolerance
DENSITY_TOL = 0.005

# hps-java Kalman model of the sensor material: radLen = (21.82 / rho) * 10 mm, rho = 2.329 g/cm3
# (KalmanPatRecHPS.java:85, MeasurementSite.java:93)
X0_SI_JAVA_MM = 21.82 / 2.329 * 10.0


# ----------------------------------------------------------------------------------------------- ray generation
def addRayGenerator(s, rnd, tracksPerEvent=1000, vertex=TARGET_TRK, phiRange=PHI_RANGE, tanLambdaRange=TANL_RANGE,
                    loglevel=None, boxes=None):
    """Geantino rays from `vertex`, uniform in phi and in eta = asinh(tanLambda). Returns the particle collection.

    boxes: optional list of (phiRange, tanLambdaRange), one generator per box with `tracksPerEvent` rays each
    (sensorRayBoxes: rays aimed at each sensor). Default: one generator over phiRange x tanLambdaRange.
    The particles depend only on the RandomNumbers seed and the event number, so recording and validation see
    the same rays for the same seed and boxes."""
    import acts
    import acts.examples
    import acts.examples.hepmc3
    from acts.examples import (EventGenerator, FixedMultiplicityGenerator, GaussianVertexGenerator,
                               ParametricParticleGenerator)
    u = acts.UnitConstants
    loglevel = acts.logging.INFO if loglevel is None else loglevel
    def generator(phis, tanls):
        return EventGenerator.Generator(
            multiplicity=FixedMultiplicityGenerator(n=1),
            vertex=GaussianVertexGenerator(stddev=acts.Vector4(0, 0, 0, 0), mean=acts.Vector4(*vertex, 0)),
            particles=ParametricParticleGenerator(
                pdg=acts.PdgParticle.eInvalid, charge=0, randomizeCharge=False, mass=0,  # geantino
                p=(1 * u.GeV, 10 * u.GeV),
                eta=tuple(math.asinh(t) for t in tanls),
                phi=tuple(phis),
                numParticles=tracksPerEvent,
                etaUniform=True))

    boxes = boxes if boxes is not None else [(phiRange, tanLambdaRange)]
    evGen = EventGenerator(level=loglevel, generators=[generator(p, t) for p, t in boxes], randomNumbers=rnd)
    s.addReader(evGen)
    conv = acts.examples.hepmc3.HepMC3InputConverter(
        level=loglevel, inputEvent=evGen.config.outputEvent, outputParticles="particles_initial",
        outputVertices="vertices_initial", mergePrimaries=False)
    s.addAlgorithm(conv)
    return conv.config.outputParticles


def sensorRayBoxes(geo, vertex=TARGET_TRK, margin=0.5):
    """Per sensor of an hps-acts geometry: (name, phiRange, tanLambdaRange) of the rays from `vertex` that hit its
    silicon rectangle (the four corners of the surface bounds), widened by `margin` mm at the sensor. Rays are
    uniform in phi and asinh(tanLambda) inside each box, i.e. nearly uniform on the (small-angle) sensor face."""
    import acts
    import numpy as np
    gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
    v = np.asarray(vertex, float)
    out = []
    for s in geo.sensors:
        sf = s.surface
        x0, y0, x1, y1 = list(sf.bounds.values())[:4]
        phis, tanls, rs = [], [], []
        for lx, ly in ((x0, y0), (x0, y1), (x1, y0), (x1, y1)):
            c = np.array(sf.localToGlobal(gctx, acts.Vector2(lx, ly), acts.Vector3(1, 0, 0))) - v
            rt = math.hypot(c[0], c[1])
            phis.append(math.atan2(c[1], c[0])); tanls.append(c[2] / rt); rs.append(rt)
        d = margin / min(rs)
        out.append((s.name, (min(phis) - d, max(phis) + d), (min(tanls) - d, max(tanls) + d)))
    return out


# ------------------------------------------------------------------------------------------ geometry + material
def buildTrackingGeometry(geometryJson, sensorMaterial="silicon", materialMap=None, **buildOptions):
    """hpsacts.buildTrackingGeometry plus the sensor material model ("silicon" default, or "mapped" + map)."""
    import hpsacts
    opts = hpsacts.BuildOptions(**buildOptions) if buildOptions else hpsacts.BuildOptions()
    geo = hpsacts.buildTrackingGeometry(str(geometryJson), opts)
    applySensorMaterial(geo, sensorMaterial, materialMap)
    return geo


def applySensorMaterial(geo, model="silicon", materialMap=None):
    """Configure the sensor material of an hps-acts geometry (see the module docstring). Returns the number of
    sensors whose material was replaced (0 for "silicon")."""
    if model not in SENSOR_MATERIAL_MODELS:
        raise ValueError(f"sensorMaterial must be one of {SENSOR_MATERIAL_MODELS}, not {model!r}")
    if model == "silicon":
        if materialMap is not None:
            raise ValueError("a material map is given but sensorMaterial is 'silicon'")
        return 0
    if materialMap is None:
        raise ValueError("sensorMaterial 'mapped' needs a material map (material_mapping.py output)")
    from acts.json import TrackingGeometryMaterialJsonConverter
    material = TrackingGeometryMaterialJsonConverter().fromFile(str(materialMap))
    mapped = {int(gid.value) if hasattr(gid, "value") else int(gid) for gid in material.surfaceMaterials}
    missing = [s.name for s in geo.sensors if _gid(s.surface.geometryId) not in mapped]
    if missing:
        raise ValueError(f"{materialMap}: no material for {len(missing)} of {len(geo.sensors)} sensors, "
                         f"e.g. {missing[:3]} (map made for another geometry?)")
    material.apply(geo.trackingGeometry)
    return len(geo.sensors)


def _gid(geometryId):
    return int(geometryId.value) if hasattr(geometryId, "value") else int(geometryId)


# --------------------------------------------------------------------------------------- recorded-step filtering
_FILTER_CODE = r"""
#include <ROOT/RVec.hxx>
#include <cmath>
#include <vector>
namespace hpsmat {
// steps kept: silicon steps and steps within dmax (3D) of a silicon step of the same ray. Positions are the recorded
// mat_x/y/z, which the ACTS Geant4 recording sets to the Geant4 pre-step point (not the midpoint).
ROOT::RVec<char> keep(const ROOT::RVec<float>& x, const ROOT::RVec<float>& y, const ROOT::RVec<float>& z,
                      const ROOT::RVec<float>& X0, double siX0, double tol, double dmax) {
  const std::size_t n = x.size();
  ROOT::RVec<char> si(n), out(n, 0);
  for (std::size_t i = 0; i < n; ++i) si[i] = std::abs(X0[i] - siX0) < tol;
  for (std::size_t i = 0; i < n; ++i) {
    if (si[i]) { out[i] = 1; continue; }
    for (std::size_t j = 0; j < n; ++j) {
      if (!si[j]) continue;
      const double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
      if (dx * dx + dy * dy + dz * dz <= dmax * dmax) { out[i] = 1; break; }
    }
  }
  return out;
}
template <typename T>
std::vector<T> sel(const ROOT::RVec<T>& v, const ROOT::RVec<char>& m) {
  if (v.size() != m.size()) return std::vector<T>(v.begin(), v.end());  // e.g. empty element fractions
  std::vector<T> o;
  o.reserve(v.size());
  for (std::size_t i = 0; i < v.size(); ++i) if (m[i]) o.push_back(v[i]);
  return o;
}
float total(const std::vector<float>& len, const std::vector<float>& x0) {
  double t = 0;
  for (std::size_t i = 0; i < len.size(); ++i) if (x0[i] > 0) t += len[i] / x0[i];
  return t;
}
}  // namespace hpsmat
"""


def filterMaterialTracks(inFile, outFile, maxDistance=ASSOCIATION_DISTANCE, siliconX0=SILICON_X0,
                         siliconX0Tol=SILICON_X0_TOL, treeName="material_tracks"):
    """Keep the recorded steps that belong to a sensor (silicon, or within maxDistance of a silicon step of the
    same ray) and recompute t_X0 / t_L0. This is the step-to-surface association rule that ACTS'
    MaterialInteractionAssignment supports as local vetos but v49 does not expose to Python; without it the mapper
    assigns every step to the nearest crossed sensor at any distance (support plates, flange, ECal included).
    Returns (rays, steps in, steps kept)."""
    import ROOT
    if not hasattr(ROOT, "hpsmat"):
        ROOT.gInterpreter.Declare(_FILTER_CODE)
    df = ROOT.RDataFrame(treeName, str(inFile))
    stepCols = [c for c in map(str, df.GetColumnNames())
                if c.startswith("mat_") or c in ("elements", "fraction")]
    nIn = df.Define("_nIn", "(double)mat_x.size()").Sum("_nIn")
    d = df.Define("_keep", f"hpsmat::keep(mat_x, mat_y, mat_z, mat_X0, {siliconX0}, {siliconX0Tol}, {maxDistance})")
    for c in stepCols:
        d = d.Redefine(c, f"hpsmat::sel({c}, _keep)")
    d = d.Redefine("t_X0", "hpsmat::total(mat_step_length, mat_X0)")
    d = d.Redefine("t_L0", "hpsmat::total(mat_step_length, mat_L0)")
    nKept = d.Define("_nKept", "(double)mat_x.size()").Sum("_nKept")
    cols = [str(c) for c in df.GetColumnNames()]
    d.Snapshot(treeName, str(outFile), cols)
    return int(df.Count().GetValue()), int(nIn.GetValue()), int(nKept.GetValue())
