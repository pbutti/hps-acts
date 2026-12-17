# Source this to get the build environment.
# key4hep (LCIO 2.23, ROOT 6.38, gcc 14.2, EL9) + ACTS v49.0.0 built locally (key4hep ships ACTS 44.3).
source /cvmfs/sw.hsf.org/key4hep/setup.sh -r 2026-04-08 >/dev/null 2>&1
export HPSACTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# ACTS v49: prepend so it wins over key4hep's ACTS 44.3
export HPSACTS_ACTS_DIR="${HPSACTS_ACTS_DIR:-$HPSACTS_DIR/../acts-install-v49}"
export CMAKE_PREFIX_PATH="$HPSACTS_ACTS_DIR:$CMAKE_PREFIX_PATH"
export LD_LIBRARY_PATH="$HPSACTS_ACTS_DIR/lib64:$LD_LIBRARY_PATH"
export PATH="$HPSACTS_DIR/build/apps:$HPSACTS_DIR/tools:$PATH"
# HPS-patched LCIO (reads hps-java/lcsim files directly; pbutti/LCIO branch hps-lcsim-compat) built against key4hep,
# installed in ../LCIO/install (override with HPSACTS_LCIO_DIR), in front of key4hep's LCIO.
export HPSACTS_LCIO_DIR="${HPSACTS_LCIO_DIR:-$(cd "$HPSACTS_DIR/../LCIO" && pwd)/install}"
export LCIO="$HPSACTS_LCIO_DIR"
export PATH="$LCIO/bin:$PATH"
export LD_LIBRARY_PATH="$LCIO/lib64:$LD_LIBRARY_PATH"
export ROOT_LIBRARY_PATH="$LCIO/lib64:$ROOT_LIBRARY_PATH"   # ROOT/cppyy (pyLCIO) search this first
export PYTHONPATH="$LCIO/python:$PYTHONPATH"
export ROOT_INCLUDE_PATH="$LCIO/include:$ROOT_INCLUDE_PATH"
export CMAKE_PREFIX_PATH="$LCIO:$CMAKE_PREFIX_PATH"
