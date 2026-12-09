add_executable(lcio_dump ${PROJECT_SOURCE_DIR}/tools/lcio_dump.cxx)
target_link_libraries(lcio_dump PRIVATE LCIO::lcio)

# fixture of tests/test_java_propagation (selected hps-java tracks as text; output in tests/data/, gitignored)
add_executable(java_propagation_fixture ${PROJECT_SOURCE_DIR}/tools/java_propagation_fixture.cxx)
target_link_libraries(java_propagation_fixture PRIVATE hpsacts)

add_executable(acts_smoke acts_smoke.cxx)
target_link_libraries(acts_smoke PRIVATE Acts::Core LCIO::lcio)

add_executable(field_check field_check.cxx)
target_link_libraries(field_check PRIVATE hpsacts)

add_executable(geometry_check geometry_check.cxx)
target_link_libraries(geometry_check PRIVATE hpsacts)

add_executable(frame_check frame_check.cxx)
target_link_libraries(frame_check PRIVATE hpsacts)

set(_geo ${PROJECT_SOURCE_DIR}/data/geometry)
set(_maps ${PROJECT_SOURCE_DIR}/data/fieldmaps)
# detector -> field map (the maps are not in git; field tests are skipped if one is missing)
set(_map_HPS_Run2021Pass2FEE 334acm3_8kg_corrected_unfolded_scaled_1.0508.dat)
set(_map_HPS_Run2021Pass1_v5 334acm3_8kg_corrected_unfolded_scaled_1.07326.dat)
set(_map_HPS_Run2021Pass1_v10-dev_14272 334acm3_8kg_corrected_unfolded_scaled_1.06172.dat)

# HPS_Run2021Pass1_v10-dev_14272 is an unreleased detector: its files are not in git (see .gitignore) and its
# tests are only added when they are present locally.
set(_dets HPS_Run2021Pass2FEE HPS_Run2021Pass1_v5)
set(_dets_detector_frame HPS_Run2021Pass2FEE)
if(EXISTS ${_geo}/HPS_Run2021Pass1_v10-dev_14272_geometry.json)
  list(APPEND _dets HPS_Run2021Pass1_v10-dev_14272)
  list(APPEND _dets_detector_frame HPS_Run2021Pass1_v10-dev_14272)
endif()

foreach(det IN LISTS _dets)
  # tracking frame (default): structure, transforms vs R x JSON, navigation vs brute force, material
  add_test(NAME geometry_check_${det}
           COMMAND geometry_check ${_geo}/${det}_geometry.json 20000)
  # tracking-frame build == R x detector-frame build
  add_test(NAME frame_check_${det}
           COMMAND frame_check ${_geo}/${det}_geometry.json 5000)
  # field map: node values, tracking frame == R B_det(R^T x), plateau B_z, lcsim samples
  add_test(NAME field_check_${det}
           COMMAND field_check ${_maps}/${_map_${det}} ${_geo}/${det}_field.txt)
  set_tests_properties(field_check_${det} PROPERTIES SKIP_RETURN_CODE 77)
endforeach()
# detector-frame builds
foreach(det IN LISTS _dets_detector_frame)
  add_test(NAME geometry_check_${det}_detector_frame
           COMMAND geometry_check --frame detector ${_geo}/${det}_geometry.json 20000)
endforeach()
# negative test: an envelope larger than half the smallest module-layer gap (25.7 mm in Pass2FEE) must be refused
add_test(NAME geometry_check_gap_too_small
         COMMAND geometry_check --envelope-beam 13 ${_geo}/HPS_Run2021Pass2FEE_geometry.json 10)
set_tests_properties(geometry_check_gap_too_small PROPERTIES
                     PASS_REGULAR_EXPRESSION "BUILD FAILED: module layers .* less than twice BuildOptions::envelopeBeam")
