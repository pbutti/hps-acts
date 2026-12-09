cmake_minimum_required(VERSION 3.20)
project(hps-acts LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 23)  # ACTS >= v49 requires C++23
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE RelWithDebInfo)
endif()

find_package(Acts 49 REQUIRED COMPONENTS Core PluginJson)
find_package(nlohmann_json 3.11 REQUIRED)
find_package(LCIO REQUIRED)
find_package(Eigen3 REQUIRED)

# LCIO's config does not always define an imported target
if(NOT TARGET LCIO::lcio)
  add_library(LCIO::lcio INTERFACE IMPORTED)
  target_include_directories(LCIO::lcio INTERFACE ${LCIO_INCLUDE_DIRS})
  target_link_libraries(LCIO::lcio INTERFACE ${LCIO_LIBRARIES})
endif()

list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)
include(HpsActsExamples)

# ACTS Examples framework (IAlgorithm, Sequencer, WhiteBoard): needed by algorithms/ and the Python module.
# Its installed headers include TBB and Boost headers.
find_package(TBB QUIET)
find_package(Boost 1.70 CONFIG QUIET)
if(TARGET TBB::tbb AND TARGET Boost::headers)
  hpsacts_import_acts_library(ActsExamples::Framework ActsExamplesFramework OPTIONAL
                              DEPENDS "Acts::Core;TBB::tbb;Boost::headers")
endif()

# Python bindings (hpsacts module, steering of the ACTS Examples Sequencer from Python). ON by default when
# Python, the ACTS Examples framework and the ACTS Python utilities (ACTS built with Python bindings) are found.
find_package(Python 3.10 QUIET COMPONENTS Interpreter Development.Module)
hpsacts_import_acts_library(ActsPython::Utilities ActsPythonUtilities OPTIONAL DEPENDS "Acts::Core")
set(_hpsacts_python_default OFF)
if(Python_FOUND AND TARGET ActsExamples::Framework AND TARGET ActsPython::Utilities
   AND EXISTS "${HPSACTS_ACTS_PREFIX}/include/ActsPython/Utilities/Macros.hpp")
  set(_hpsacts_python_default ON)
endif()
option(HPSACTS_BUILD_PYTHON "Build the hpsacts Python module (import hpsacts)" ${_hpsacts_python_default})
message(STATUS "HPSACTS_BUILD_PYTHON: ${HPSACTS_BUILD_PYTHON}")
if(HPSACTS_BUILD_PYTHON)
  if(NOT Python_FOUND)
    message(FATAL_ERROR "HPSACTS_BUILD_PYTHON: Python (Interpreter + Development.Module) not found")
  endif()
  if(NOT TARGET ActsExamples::Framework)
    hpsacts_import_acts_library(ActsExamples::Framework ActsExamplesFramework)  # FATAL_ERROR with the reason
    message(FATAL_ERROR "HPSACTS_BUILD_PYTHON: TBB or Boost not found (needed by the ActsExamples headers)")
  endif()
  hpsacts_import_acts_library(ActsPython::Utilities ActsPythonUtilities)  # FATAL_ERROR if missing
  if(NOT EXISTS "${HPSACTS_ACTS_PREFIX}/include/ActsPython/Utilities/Macros.hpp")
    message(FATAL_ERROR "HPSACTS_BUILD_PYTHON: ${HPSACTS_ACTS_PREFIX}/include/ActsPython/Utilities/Macros.hpp "
                        "not found: build ACTS with -DACTS_BUILD_PYTHON_BINDINGS=ON")
  endif()
  # Our module is loaded next to ACTS's: it must be built for the same Python ABI.
  set(_acts_core_module "${HPSACTS_ACTS_PREFIX}/python/acts/ActsPythonBindings.${Python_SOABI}.so")
  if(NOT EXISTS "${_acts_core_module}")
    message(FATAL_ERROR "HPSACTS_BUILD_PYTHON: ${_acts_core_module} not found: the ACTS Python bindings were "
                        "built for another Python than ${Python_EXECUTABLE} (${Python_VERSION}, ${Python_SOABI})")
  endif()
  include(ExternSources)
  add_subdirectory(thirdparty/pybind11)
endif()

enable_testing()
add_subdirectory(src)
add_subdirectory(apps)
add_subdirectory(mapping)
add_subdirectory(tests)
# ACTS Examples algorithms (hpsacts_algorithms): built whenever the Examples framework is available
if(TARGET ActsExamples::Framework)
  add_subdirectory(algorithms)
endif()
if(HPSACTS_BUILD_PYTHON)
  add_subdirectory(python)
endif()
