# ACTS Examples algorithms of hps-acts (IAlgorithm/IReader/IWriter implementations), steered from Python through
# the hpsacts module. Linked against the installed ACTS Examples libraries (see cmake/HpsActsExamples.cmake);
# headers of Examples libraries that ACTS does not install come from ACTS_SOURCE_DIR via the imported targets.
add_library(hpsacts_algorithms SHARED
  hpsacts/algorithms/HpsEventCounterAlgorithm.cxx
  hpsacts/algorithms/HpsLcioReader.cxx
  hpsacts/algorithms/HpsLcioCheckAlgorithm.cxx
  hpsacts/algorithms/HpsMeasurementMaker.cxx
  hpsacts/algorithms/HpsProtoTrackCreator.cxx
  hpsacts/algorithms/HpsRefitCheckAlgorithm.cxx)
target_include_directories(hpsacts_algorithms PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(hpsacts_algorithms PUBLIC hpsacts hpsacts_mapping ActsExamples::Framework Acts::Core LCIO::lcio)
