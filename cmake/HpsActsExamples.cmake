# Imported targets for the parts of ACTS that the install provides without CMake targets:
#  - the Examples libraries (libActsExamples*.so; no ActsExamples target is exported, and only the Framework,
#    TGeoDetector and ITkModuleSplitting headers are installed: the include/ dirs of TrackFinding, TrackFitting,
#    Io/Root, ... must come from the ACTS source tree, ACTS_SOURCE_DIR);
#  - the Python utilities (libActsPythonUtilities.so, headers include/ActsPython/Utilities).
#
#   hpsacts_import_acts_library(<target> <libname>
#       [SOURCE_INCLUDE <dir under ACTS_SOURCE_DIR> HEADER <a header in it>]
#       [DEPENDS <targets>...] [OPTIONAL])
#
# creates the IMPORTED target <target> for lib<libname>.so from the ACTS install, with the include dir from the
# source tree if SOURCE_INCLUDE is given. Without OPTIONAL a missing library or header is a FATAL_ERROR; with
# OPTIONAL the target is simply not created (test with if(TARGET ...)).

get_filename_component(HPSACTS_ACTS_PREFIX "${Acts_DIR}/../../.." ABSOLUTE)
set(ACTS_SOURCE_DIR "$ENV{ACTS_SOURCE_DIR}" CACHE PATH
    "ACTS source tree of the same version as the install: Examples headers that are not installed come from here")

function(hpsacts_import_acts_library target libname)
  cmake_parse_arguments(ARG "OPTIONAL" "SOURCE_INCLUDE;HEADER" "DEPENDS" ${ARGN})
  if(TARGET ${target})
    return()
  endif()
  find_library(HPSACTS_LIB_${libname} NAMES ${libname}
               HINTS ${HPSACTS_ACTS_PREFIX} PATH_SUFFIXES lib64 lib NO_DEFAULT_PATH)
  if(NOT HPSACTS_LIB_${libname})
    if(ARG_OPTIONAL)
      return()
    endif()
    message(FATAL_ERROR "lib${libname}.so not found in the ACTS install ${HPSACTS_ACTS_PREFIX}/lib64. "
                        "Build ACTS with -DACTS_BUILD_EXAMPLES=ON (and -DACTS_BUILD_PYTHON_BINDINGS=ON for "
                        "ActsPythonUtilities), or point CMAKE_PREFIX_PATH / HPSACTS_ACTS_DIR at such an install.")
  endif()
  set(_inc "")
  if(ARG_SOURCE_INCLUDE)
    if(NOT ACTS_SOURCE_DIR OR NOT EXISTS "${ACTS_SOURCE_DIR}/CMakeLists.txt")
      if(ARG_OPTIONAL)
        return()
      endif()
      message(FATAL_ERROR "${libname}: its headers are not installed by ACTS and must come from the ACTS source "
                          "tree. Set ACTS_SOURCE_DIR (env or -D) to the ACTS v${Acts_VERSION} sources "
                          "(env.sh does this).")
    endif()
    find_path(HPSACTS_INC_${libname} ${ARG_HEADER}
              HINTS ${ACTS_SOURCE_DIR}/${ARG_SOURCE_INCLUDE} NO_DEFAULT_PATH)
    if(NOT HPSACTS_INC_${libname})
      if(ARG_OPTIONAL)
        return()
      endif()
      message(FATAL_ERROR "${libname}: ${ARG_HEADER} not found in ${ACTS_SOURCE_DIR}/${ARG_SOURCE_INCLUDE}")
    endif()
    set(_inc ${HPSACTS_INC_${libname}})
  endif()
  add_library(${target} SHARED IMPORTED GLOBAL)
  set_target_properties(${target} PROPERTIES IMPORTED_LOCATION "${HPSACTS_LIB_${libname}}")
  if(_inc)
    set_target_properties(${target} PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${_inc}")
  endif()
  if(ARG_DEPENDS)
    set_target_properties(${target} PROPERTIES INTERFACE_LINK_LIBRARIES "${ARG_DEPENDS}")
  endif()
  if(_inc)
    message(STATUS "ACTS library ${target}: ${HPSACTS_LIB_${libname}} (headers: ${_inc})")
  else()
    message(STATUS "ACTS library ${target}: ${HPSACTS_LIB_${libname}}")
  endif()
endfunction()

# The ACTS source tree must be the version of the install, or the headers taken from it can disagree with the
# compiled libraries (silent ODR/ABI problems).
if(ACTS_SOURCE_DIR AND EXISTS "${ACTS_SOURCE_DIR}/version_number")
  file(STRINGS "${ACTS_SOURCE_DIR}/version_number" _acts_src_version LIMIT_COUNT 1)
  if(NOT _acts_src_version VERSION_EQUAL Acts_VERSION)
    message(FATAL_ERROR "ACTS_SOURCE_DIR=${ACTS_SOURCE_DIR} is v${_acts_src_version}, the install is "
                        "v${Acts_VERSION}: the Examples headers must come from the same version")
  endif()
endif()
