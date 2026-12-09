# Measurement mapper (sequencer plan, Step 1b): hps-java strip clusters -> ACTS 1D measurements.
add_library(hpsacts_mapping SHARED
  hpsacts/HpsCellId.cxx
  hpsacts/HpsSensorLookup.cxx
  hpsacts/HpsMeasurementMapper.cxx
  hpsacts/HpsLcioClusters.cxx)
target_include_directories(hpsacts_mapping PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(hpsacts_mapping PUBLIC hpsacts Acts::Core LCIO::lcio)

add_executable(mapper_check mapper_check.cxx)
target_link_libraries(mapper_check PRIVATE hpsacts_mapping)
