# Sources of the external dependencies that hps-acts fetches at configure time (pattern of ACTS and actso2).
#
# pybind11: must be the SAME version as the one the installed ACTS Python bindings were built with, so that our
# module and acts.ActsPythonBindings share pybind11's internals (same "__pybind11_internals_v<N>_<abi>__" key)
# and can pass objects (TrackingGeometry, MagneticFieldProvider, IAlgorithm, ...) to each other.
# ACTS v49.0.0 pins v3.0.1 (acts/CMakeLists.txt: _acts_pybind11_version; acts-build-lcg110/CMakeCache.txt:
# ACTS_PYBIND11_SOURCE). To build offline, point FetchContent at an existing checkout of the same version, e.g.
#   -DFETCHCONTENT_SOURCE_DIR_PYBIND11=$ACTS_SOURCE_DIR/../acts-build-lcg110/_deps/pybind11-src
set(HPSACTS_PYBIND11_VERSION 3.0.1 CACHE STRING
    "pybind11 version; must equal the one the installed ACTS Python bindings use (ACTS v49: 3.0.1)")
set(HPSACTS_PYBIND11_SOURCE
    "GIT_REPOSITORY;https://github.com/pybind/pybind11.git;GIT_TAG;v${HPSACTS_PYBIND11_VERSION};GIT_SHALLOW;TRUE"
    CACHE STRING "Source to take pybind11 from (FetchContent_Declare arguments)")
mark_as_advanced(HPSACTS_PYBIND11_VERSION HPSACTS_PYBIND11_SOURCE)
