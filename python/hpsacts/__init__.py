"""HPS SVT tracking with ACTS.

Geometry and field builders that return ACTS Python objects, and the hps-acts ACTS Examples algorithms, for
steering an ``acts.examples.Sequencer`` from Python::

    import acts, acts.examples, hpsacts
    geo = hpsacts.buildTrackingGeometry("HPS_Run2021Pass2FEE_geometry.json")   # tracking frame by default
    field = hpsacts.loadFieldMap(hpsacts.FieldMapConfig("334acm3_...dat"))      # acts.MagneticFieldProvider
    tg = geo.trackingGeometry                                                     # acts.TrackingGeometry

Everything is in the HPS tracking frame unless ``frame=hpsacts.Frame.Detector`` is requested.
"""

# acts must be imported first: it registers the ACTS types (TrackingGeometry, MagneticFieldProvider, IAlgorithm,
# ...) that the compiled module uses. _hpsacts imports them itself as well; this keeps the order explicit.
import acts  # noqa: F401
import acts.examples  # noqa: F401

from ._hpsacts import (  # noqa: F401
    BeamSpotMismatch,
    BuildOptions,
    FieldMapConfig,
    Frame,
    HpsEventCounterAlgorithm,
    JavaSeedParameters,
    HpsLcioCheckAlgorithm,
    HpsLcioReader,
    HpsMeasurementMaker,
    HpsProtoTrackCreator,
    HpsRefitCheckAlgorithm,
    HpsSensor,
    HpsTrackingGeometry,
    KalmanBeamSpot,
    ProtoTrackSource,
    buildTrackingGeometry,
    loadFieldMap,
    parseFrame,
    readKalmanBeamSpot,
)

# HpsFitComparisonWriter (the refit monitoring, plan section 3b Component 6) exists only in the ROOT
# build (HPSACTS_HAVE_ROOT); the chain gives a clear error when it is missing.
try:
    from ._hpsacts import HpsFitComparisonWriter  # noqa: F401
except ImportError:  # built without ROOT: the --monitoring option of the chains is unavailable
    HpsFitComparisonWriter = None

__all__ = [
    "BeamSpotMismatch",
    "BuildOptions",
    "FieldMapConfig",
    "Frame",
    "HpsEventCounterAlgorithm",
    "HpsFitComparisonWriter",
    "JavaSeedParameters",
    "HpsLcioCheckAlgorithm",
    "HpsLcioReader",
    "HpsMeasurementMaker",
    "HpsProtoTrackCreator",
    "HpsRefitCheckAlgorithm",
    "HpsSensor",
    "HpsTrackingGeometry",
    "KalmanBeamSpot",
    "ProtoTrackSource",
    "buildTrackingGeometry",
    "loadFieldMap",
    "parseFrame",
    "readKalmanBeamSpot",
]
