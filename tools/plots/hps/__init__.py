"""hps - HPS ACTS refit-chain monitoring plots (vendored into hps-acts, 2026-12-12).

All HPS plot work lives in hps-acts (tools/plots/hps); indetmplib is used READ-ONLY for
its general plotting API (common.alignmentUtils.singleGausIterative, common.io.doLegend,
the standard colour/marker sets). No hps-act-specific code belongs there.

The indetmplib root is found via $INDETMPLIB_DIR, else the sibling checkout
<repo-root>/../actso2/indetmplib, and appended to sys.path before monitoring_io imports
common.* (the entry scripts put this package's parent on sys.path themselves).
"""
import os
import sys

_indetmplib = os.environ.get("INDETMPLIB_DIR")
if _indetmplib is None or not os.path.isdir(os.path.join(_indetmplib, "common")):
    # tools/plots/hps/__init__.py -> hps-acts -> HPS -> sw -> sibling actso2/indetmplib
    _guess = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir, os.pardir,
                                          os.pardir, os.pardir, os.pardir,
                                          "actso2", "indetmplib"))
    if os.path.isdir(os.path.join(_guess, "common")):
        _indetmplib = _guess
if _indetmplib and os.path.isdir(os.path.join(_indetmplib, "common")):
    if _indetmplib not in sys.path:
        sys.path.append(_indetmplib)
    os.environ.setdefault("INDETMPLIB_DIR", _indetmplib)
else:
    raise ImportError(
        "indetmplib (its common/ plotting API) not found: set $INDETMPLIB_DIR to the "
        "indetmplib checkout root (it is used read-only by the hps plot package)")
