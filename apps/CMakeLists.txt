add_executable(lcio_dump ${PROJECT_SOURCE_DIR}/tools/lcio_dump.cxx)
target_link_libraries(lcio_dump PRIVATE LCIO::lcio)

add_executable(acts_smoke acts_smoke.cxx)
target_link_libraries(acts_smoke PRIVATE Acts::Core LCIO::lcio)

add_executable(field_check field_check.cxx)
target_link_libraries(field_check PRIVATE hpsacts)

add_executable(geometry_check geometry_check.cxx)
target_link_libraries(geometry_check PRIVATE hpsacts)
foreach(det HPS_Run2021Pass2FEE HPS_Run2021Pass1_v5)
  add_test(NAME geometry_check_${det}
           COMMAND geometry_check ${PROJECT_SOURCE_DIR}/data/geometry/${det}_geometry.json 20000)
endforeach()
