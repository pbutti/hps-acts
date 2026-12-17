# Source this to get the build environment. Works in bash AND zsh (2026-12-12): the tool
# shells / login shells of this project run under either, and the historical BASH_SOURCE-only
# self-path detection silently resolved $HPSACTS_DIR to the CWD under zsh.
# LCG_110 x86_64-el9-gcc14-opt (gcc 14.3, Python 3.13, ROOT 6.40.02 built with C++20, stock LCIO 2.23.02)
# + ACTS v49.0.0 built locally with Python bindings and Examples (../acts-install-v49-lcg110)
# + HPS-patched LCIO built against LCG_110 (../LCIO/install-lcg110, pbutti/LCIO branch hps-lcsim-compat).
# Fallback: env-key4hep.sh (key4hep 2026-04-08 + ../acts-install-v49 + ../LCIO/install).

# Self path of this sourced file: bash, zsh, then best effort.
if [ -n "${BASH_VERSION:-}" ]; then
    _HPS_ENV_SRC=${BASH_SOURCE[0]}
elif [ -n "${ZSH_VERSION:-}" ]; then
    _HPS_ENV_SRC=${(%):-%x}
else
    _HPS_ENV_SRC=$0
fi
export HPSACTS_DIR="$(cd "$(dirname "$_HPS_ENV_SRC")" && pwd)"
_HPS_TOP="$(cd "$HPSACTS_DIR/.." && pwd)"
unset _HPS_ENV_SRC

source /cvmfs/sft.cern.ch/lcg/views/LCG_110/x86_64-el9-gcc14-opt/setup.sh

# Keep every cache off $HOME (1.2 GB quota). ACTS codegen uses uv.
export UV_CACHE_DIR="$_HPS_TOP/tools/uv-cache"
export UV_PYTHON_INSTALL_DIR="$_HPS_TOP/tools/uv-python"
export UV_TOOL_DIR="$_HPS_TOP/tools/uv-tools"
export XDG_CACHE_HOME="$_HPS_TOP/tools/xdg-cache"
export PIP_CACHE_DIR="$_HPS_TOP/tools/pip-cache"
export CCACHE_DIR="$_HPS_TOP/tools/ccache"

# ACTS v49 (Python bindings + Examples): PATH, LD_LIBRARY_PATH, PYTHONPATH (import acts).
# The upstream bin/this_acts.sh is NOT sourced: its python/setup.sh locates itself via
# ${0:a:h} when run under zsh, which misresolves when sourced from this file (a silent
# "No module named 'acts'"). The installed layout is fixed, so set the three paths directly.
export HPSACTS_ACTS_DIR="${HPSACTS_ACTS_DIR:-$_HPS_TOP/acts-install-v49-lcg110}"
if [ -d "$HPSACTS_ACTS_DIR" ]; then
    export PATH="$HPSACTS_ACTS_DIR/bin:$PATH"
    export LD_LIBRARY_PATH="$HPSACTS_ACTS_DIR/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    export PYTHONPATH="$HPSACTS_ACTS_DIR/python${PYTHONPATH:+:$PYTHONPATH}"
fi
export CMAKE_PREFIX_PATH="$HPSACTS_ACTS_DIR:$CMAKE_PREFIX_PATH"
# ACTS source tree: Examples headers that are not installed (Algorithms/*, Io/*) come from here.
export ACTS_SOURCE_DIR="$_HPS_TOP/acts"

# hps-acts build tree (default build-lcg110; e.g. HPSACTS_BUILD_DIR=$HPSACTS_DIR/build-py): its apps go on PATH and
# its python/ dir on PYTHONPATH (import hpsacts; the package is assembled in <build>/python/hpsacts).
export HPSACTS_BUILD_DIR="${HPSACTS_BUILD_DIR:-$HPSACTS_DIR/build-lcg110}"
export PATH="$HPSACTS_BUILD_DIR/apps:$HPSACTS_DIR/tools:$PATH"
export PYTHONPATH="$HPSACTS_BUILD_DIR/python${PYTHONPATH:+:$PYTHONPATH}"
# HPS-patched LCIO (reads hps-java/lcsim files directly), in front of LCG's stock LCIO 2.23.02: branch
# hps-lcsim-compat of github.com/pbutti/LCIO (= v02-23-02 + patches/lcio-v02-23-02-lcsim-v3-compat.patch), built
# against this LCG_110 view and installed in ../LCIO/install-lcg110 (override with HPSACTS_LCIO_DIR).
# ROOT_LIBRARY_PATH: ROOT/cppyy (pyLCIO) search it first.
export HPSACTS_LCIO_DIR="${HPSACTS_LCIO_DIR:-$_HPS_TOP/LCIO/install-lcg110}"
export LCIO="$HPSACTS_LCIO_DIR"
export PATH="$LCIO/bin:$PATH"
export LD_LIBRARY_PATH="$LCIO/lib64:$LD_LIBRARY_PATH"
export ROOT_LIBRARY_PATH="$LCIO/lib64:$ROOT_LIBRARY_PATH"
export PYTHONPATH="$LCIO/python:$PYTHONPATH"
export ROOT_INCLUDE_PATH="$LCIO/include:$ROOT_INCLUDE_PATH"
export CMAKE_PREFIX_PATH="$LCIO:$CMAKE_PREFIX_PATH"
unset _HPS_TOP
