add_library(hpsacts SHARED hpsacts/HpsField.cxx hpsacts/HpsGeometry.cxx hpsacts/HpsTrackParams.cxx)
target_include_directories(hpsacts PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(hpsacts PUBLIC Acts::Core LCIO::lcio nlohmann_json::nlohmann_json)
