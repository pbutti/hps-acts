# Source this to get the build environment.
# LCG_110 x86_64-el9-gcc14-opt (gcc 14.3, Python 3.13, ROOT 6.40.02 built with C++20, stock LCIO 2.23.02)
# + ACTS v49.0.0 built locally with Python bindings and Examples (../acts-install-v49-lcg110)
# + HPS-patched LCIO built against LCG_110 (../LCIO/install-lcg110, branch hps-lcsim-compat).
# Fallback: env-key4hep.sh (key4hep 2026-04-08 + ../acts-install-v49 + ../LCIO/install).
source /cvmfs/sft.cern.ch/lcg/views/LCG_110/x86_64-el9-gcc14-opt/setup.sh
export HPSACTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
_HPS_TOP="$(cd "$HPSACTS_DIR/.." && pwd)"

# Keep every cache off $HOME (1.2 GB quota). ACTS codegen uses uv.
export UV_CACHE_DIR="$_HPS_TOP/tools/uv-cache"
export UV_PYTHON_INSTALL_DIR="$_HPS_TOP/tools/uv-python"
export UV_TOOL_DIR="$_HPS_TOP/tools/uv-tools"
export XDG_CACHE_HOME="$_HPS_TOP/tools/xdg-cache"
export PIP_CACHE_DIR="$_HPS_TOP/tools/pip-cache"
export CCACHE_DIR="$_HPS_TOP/tools/ccache"

# ACTS v49 (Python bindings + Examples). this_acts.sh sets PATH, LD_LIBRARY_PATH and PYTHONPATH (import acts).
export HPSACTS_ACTS_DIR="${HPSACTS_ACTS_DIR:-$_HPS_TOP/acts-install-v49-lcg110}"
if [ -f "$HPSACTS_ACTS_DIR/bin/this_acts.sh" ]; then
    source "$HPSACTS_ACTS_DIR/bin/this_acts.sh" >/dev/null
else
    export LD_LIBRARY_PATH="$HPSACTS_ACTS_DIR/lib64:$LD_LIBRARY_PATH"
fi
export CMAKE_PREFIX_PATH="$HPSACTS_ACTS_DIR:$CMAKE_PREFIX_PATH"
# ACTS source tree: Examples headers that are not installed (Algorithms/*, Io/*) come from here.
export ACTS_SOURCE_DIR="$_HPS_TOP/acts"

# hps-acts build tree (default build-lcg110; e.g. HPSACTS_BUILD_DIR=$HPSACTS_DIR/build-py): its apps go on PATH and
# its python/ dir on PYTHONPATH (import hpsacts; the package is assembled in <build>/python/hpsacts).
export HPSACTS_BUILD_DIR="${HPSACTS_BUILD_DIR:-$HPSACTS_DIR/build-lcg110}"
export PATH="$HPSACTS_BUILD_DIR/apps:$HPSACTS_DIR/tools:$PATH"
export PYTHONPATH="$HPSACTS_BUILD_DIR/python${PYTHONPATH:+:$PYTHONPATH}"
# HPS-patched LCIO (reads hps-java/lcsim files directly), in front of LCG's stock LCIO
source "$_HPS_TOP/LCIO/env-hps-lcg110.sh"
unset _HPS_TOP
