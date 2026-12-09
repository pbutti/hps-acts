# pybind11, fetched at configure time into the build tree (_deps/), never into $HOME.
include(FetchContent)

message(STATUS "Building pybind11 ${HPSACTS_PYBIND11_VERSION} as part of hps-acts")
FetchContent_Declare(pybind11 SYSTEM ${HPSACTS_PYBIND11_SOURCE})
set(PYBIND11_TEST OFF)
set(PYBIND11_INSTALL OFF)
set(PYBIND11_FINDPYTHON ON)  # use the Python found by the top-level find_package(Python)
FetchContent_MakeAvailable(pybind11)

# Guard the ABI requirement: a different pybind11 version can mean a different internals key, and then
# ACTS's types are unknown to our module (e.g. "Unable to convert function return value to a Python type").
file(STRINGS "${pybind11_SOURCE_DIR}/include/pybind11/detail/common.h" _pb_ver
     REGEX "^#define PYBIND11_VERSION_(MAJOR|MINOR|MICRO) ")
string(REGEX REPLACE ".*MAJOR ([0-9]+).*MINOR ([0-9]+).*MICRO ([0-9]+).*" "\\1.\\2.\\3" _pb_ver "${_pb_ver}")
if(NOT _pb_ver VERSION_EQUAL HPSACTS_PYBIND11_VERSION)
  message(FATAL_ERROR "pybind11 at ${pybind11_SOURCE_DIR} is ${_pb_ver}, expected ${HPSACTS_PYBIND11_VERSION} "
                      "(the version of the installed ACTS Python bindings)")
endif()
message(STATUS "pybind11 ${_pb_ver} from ${pybind11_SOURCE_DIR}")
