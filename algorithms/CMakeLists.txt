# ACTS Examples algorithms of hps-acts (IAlgorithm/IReader/IWriter implementations), steered from Python through
# the hpsacts module. Linked against the installed ACTS Examples libraries (see cmake/HpsActsExamples.cmake);
# headers of Examples libraries that ACTS does not install come from ACTS_SOURCE_DIR via the imported targets.
#
# HpsFitComparisonWriter (the standing monitoring of the refit chain: ROOT trees + JSON summary, plan section 3b
# Component 6) needs ROOT: it is built only where CMake found ROOT (LCG_110 and key4hep both provide it); the
# pybind registration then exists too (HPSACTS_HAVE_ROOT), and the chain's --monitoring option works. Without
# ROOT the rest of the library is unchanged.
set(HPSACTS_ALGORITHMS_SOURCES
  hpsacts/algorithms/HpsEventCounterAlgorithm.cxx
  hpsacts/algorithms/HpsLcioReader.cxx
  hpsacts/algorithms/HpsLcioCheckAlgorithm.cxx
  hpsacts/algorithms/HpsMeasurementMaker.cxx
  hpsacts/algorithms/HpsProtoTrackCreator.cxx
  hpsacts/algorithms/HpsRefitCheckAlgorithm.cxx)
find_package(ROOT CONFIG QUIET)
if(ROOT_FOUND)
  list(APPEND HPSACTS_ALGORITHMS_SOURCES hpsacts/algorithms/HpsFitComparisonWriter.cxx)
else()
  message(WARNING "ROOT not found: HpsFitComparisonWriter (refit monitoring, plan 3b Component 6) "
                  "is NOT built; the refit chain's --monitoring option will not work")
endif()
add_library(hpsacts_algorithms SHARED ${HPSACTS_ALGORITHMS_SOURCES})
target_include_directories(hpsacts_algorithms PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(hpsacts_algorithms PUBLIC hpsacts hpsacts_mapping ActsExamples::Framework Acts::Core LCIO::lcio)
if(ROOT_FOUND)
  target_link_libraries(hpsacts_algorithms PUBLIC ROOT::Core ROOT::RIO ROOT::Tree)
  target_compile_definitions(hpsacts_algorithms PUBLIC HPSACTS_HAVE_ROOT=1)
endif()
