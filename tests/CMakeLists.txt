# Unit and data tests of the measurement mapper (Boost.Test, like ACTS).
find_package(Boost 1.70 CONFIG REQUIRED COMPONENTS unit_test_framework)

set(HPSACTS_GEOMETRY_DIR ${PROJECT_SOURCE_DIR}/data/geometry)
set(HPSACTS_TEST_SLCIO "${PROJECT_SOURCE_DIR}/../muon_filt_readout_recon.slcio"
    CACHE FILEPATH "hps-java recon slcio for the LCIO data test (skipped if missing)")
set(HPSACTS_TEST_LCIO_EVENTS -1 CACHE STRING
    "events read by the CTest entries of test_mapper_lcio (-1 = whole file, 4816 events in ~3 s)")

function(hpsacts_add_test name)
  add_executable(${name} ${name}.cxx)
  target_link_libraries(${name} PRIVATE hpsacts_mapping Boost::unit_test_framework)
  target_compile_definitions(${name} PRIVATE BOOST_TEST_DYN_LINK)
endfunction()

foreach(t test_cellid test_mapper_synthetic test_mapper_jsonl test_mapper_lcio test_lcio_trackstates)
  hpsacts_add_test(${t})
endforeach()

# data tests print "HPSACTS_SKIP" and pass when their input file is missing
set(_skip SKIP_REGULAR_EXPRESSION "HPSACTS_SKIP")
set(_v10 ${HPSACTS_GEOMETRY_DIR}/HPS_Run2021Pass1_v10-dev_14272)

add_test(NAME mapper_cellid COMMAND test_cellid -- --hits ${_v10}_hits.jsonl)
set_tests_properties(mapper_cellid PROPERTIES ${_skip} LABELS mapper)

add_test(NAME mapper_synthetic COMMAND test_mapper_synthetic
         -- --geometry ${HPSACTS_GEOMETRY_DIR}/HPS_Run2021Pass2FEE_geometry.json)
set_tests_properties(mapper_synthetic PROPERTIES ${_skip} LABELS mapper)

add_test(NAME mapper_jsonl_v10dev COMMAND test_mapper_jsonl
         -- --geometry ${_v10}_geometry.json --hits ${_v10}_hits.jsonl)
set_tests_properties(mapper_jsonl_v10dev PROPERTIES ${_skip} LABELS "mapper;data")

add_test(NAME mapper_lcio_v10dev COMMAND test_mapper_lcio
         -- --geometry ${_v10}_geometry.json --hits ${_v10}_hits.jsonl --slcio ${HPSACTS_TEST_SLCIO}
            --events ${HPSACTS_TEST_LCIO_EVENTS})
set_tests_properties(mapper_lcio_v10dev PROPERTIES ${_skip} LABELS "mapper;data")

# negative tests: the v10-dev clusters on the Pass2FEE planes must be flagged off-plane (main plan: dw -2.07..+1.28 mm)
set(_p2 ${HPSACTS_GEOMETRY_DIR}/HPS_Run2021Pass2FEE)
add_test(NAME mapper_jsonl_pass2fee_mismatch COMMAND test_mapper_jsonl
         -- --geometry ${_p2}_geometry.json --hits ${_p2}_hits.jsonl --mismatched 1)
set_tests_properties(mapper_jsonl_pass2fee_mismatch PROPERTIES ${_skip} LABELS "mapper;data")
add_test(NAME mapper_lcio_pass2fee_mismatch COMMAND test_mapper_lcio
         -- --geometry ${_p2}_geometry.json --hits ${_p2}_hits.jsonl --slcio ${HPSACTS_TEST_SLCIO}
            --events ${HPSACTS_TEST_LCIO_EVENTS} --mismatched 1)
set_tests_properties(mapper_lcio_pass2fee_mismatch PROPERTIES ${_skip} LABELS "mapper;data")

# LCIO <-> ACTS track-parameter conversion (HpsTrackParams, plan section 3b, unit tests 1-3); no input files
add_executable(test_track_params test_track_params.cxx)
target_link_libraries(test_track_params PRIVATE hpsacts Boost::unit_test_framework)
target_compile_definitions(test_track_params PRIVATE BOOST_TEST_DYN_LINK)
add_test(NAME track_params COMMAND test_track_params)
set_tests_properties(track_params PROPERTIES LABELS params)

# Truth proto tracks + truth-smeared seeds (HpsTruthProtoTracks, plan section 3b Component 4);
# synthetic, no input files
add_executable(test_truth_prototracks test_truth_prototracks.cxx)
target_link_libraries(test_truth_prototracks PRIVATE hpsacts Boost::unit_test_framework)
target_compile_definitions(test_truth_prototracks PRIVATE BOOST_TEST_DYN_LINK)
add_test(NAME truth_prototracks COMMAND test_truth_prototracks)
set_tests_properties(truth_prototracks PROPERTIES LABELS prototracks)

# Java proto tracks + java/truth-smeared seeds (HpsJavaProtoTracks, plan section 3b Component 4
# `java` source, config design 2026-12-12); synthetic, no input files
add_executable(test_java_prototracks test_java_prototracks.cxx)
target_link_libraries(test_java_prototracks PRIVATE hpsacts Boost::unit_test_framework)
target_compile_definitions(test_java_prototracks PRIVATE BOOST_TEST_DYN_LINK)
add_test(NAME java_prototracks COMMAND test_java_prototracks)
set_tests_properties(java_prototracks PROPERTIES LABELS prototracks)

# Patched C++ LCIO reader vs lcsim on the Track/TrackState records of an hps-java file (bLocal position, cov,
# reference point). The fixture dumps the tracks as lcsim reads them (needs java, the hps-java distribution jar and
# the detector in tools/lcsim-cache; skipped otherwise). Without that dump the test still runs its intrinsic checks.
set(HPSACTS_TEST_DETECTOR HPS_Run2021Pass1_v10-dev_14272 CACHE STRING "detector of HPSACTS_TEST_SLCIO")
set(HPSACTS_TEST_RUN 14272 CACHE STRING "run number of HPSACTS_TEST_SLCIO")
set(_lcsim_ref ${CMAKE_CURRENT_BINARY_DIR}/trackstates_lcsim.txt)
add_test(NAME lcio_trackstates_lcsim_reference
         COMMAND ${PROJECT_SOURCE_DIR}/tools/lcsim_trackstate_reference.sh ${HPSACTS_TEST_SLCIO}
                 ${HPSACTS_TEST_DETECTOR} ${HPSACTS_TEST_RUN} ${HPSACTS_TEST_LCIO_EVENTS} ${_lcsim_ref})
set_tests_properties(lcio_trackstates_lcsim_reference PROPERTIES
                     SKIP_RETURN_CODE 77 FIXTURES_SETUP lcsim_trackstates LABELS "lcio;data")
add_test(NAME lcio_trackstates COMMAND test_lcio_trackstates
         -- --slcio ${HPSACTS_TEST_SLCIO} --reference ${_lcsim_ref} --events ${HPSACTS_TEST_LCIO_EVENTS})
set_tests_properties(lcio_trackstates PROPERTIES ${_skip}
                     FIXTURES_REQUIRED lcsim_trackstates LABELS "lcio;data")
# The same comparison on the file converted to LCIO 2.16 by tools/lcsim_to_lcio2.py (bLocal dropped there).
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND AND EXISTS ${HPSACTS_TEST_SLCIO})
  set(_converted ${CMAKE_CURRENT_BINARY_DIR}/converted_v216.slcio)
  add_test(NAME lcio_convert_v216
           COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/lcsim_to_lcio2.py ${HPSACTS_TEST_SLCIO} ${_converted})
  set_tests_properties(lcio_convert_v216 PROPERTIES FIXTURES_SETUP lcio_converted LABELS "lcio;data")
  add_test(NAME lcio_trackstates_converted COMMAND test_lcio_trackstates
           -- --slcio ${_converted} --reference ${_lcsim_ref} --events ${HPSACTS_TEST_LCIO_EVENTS} --no-blocal 1)
  set_tests_properties(lcio_trackstates_converted PROPERTIES ${_skip}
                       FIXTURES_REQUIRED "lcio_converted;lcsim_trackstates" LABELS "lcio;data")
endif()

# ACTS propagation vs hps-java's smoothed track states (plan section 3b, "Propagation tests against Java's smoothed
# states"). Needs the v10-dev geometry, its field map and the fixture written by tools/java_propagation_fixture.cxx
# (apps target java_propagation_fixture; tests/data/ is gitignored); skipped (exit 77) if one is missing.
#   build-*/apps/java_propagation_fixture <recon.slcio> tests/data/java_propagation_fixture.txt
set(HPSACTS_TEST_JAVAPROP_FIXTURE "${PROJECT_SOURCE_DIR}/tests/data/java_propagation_fixture.txt"
    CACHE FILEPATH "fixture of test_java_propagation (tools/java_propagation_fixture.cxx; skipped if missing)")
set(_v10_map ${PROJECT_SOURCE_DIR}/data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat)
add_executable(test_java_propagation test_java_propagation.cxx)
target_link_libraries(test_java_propagation PRIVATE hpsacts Boost::unit_test_framework)
target_compile_definitions(test_java_propagation PRIVATE BOOST_TEST_DYN_LINK)
add_test(NAME java_propagation COMMAND test_java_propagation
         -- --geometry ${_v10}_geometry.json --fieldmap ${_v10_map} --fixture ${HPSACTS_TEST_JAVAPROP_FIXTURE})
set_tests_properties(java_propagation PROPERTIES ${_skip} SKIP_RETURN_CODE 77 LABELS propagation)
# the same checks over the whole recon file (known outliers of the full sample allowed, see the test)
add_test(NAME java_propagation_file COMMAND test_java_propagation
         -- --geometry ${_v10}_geometry.json --fieldmap ${_v10_map} --slcio ${HPSACTS_TEST_SLCIO}
            --events ${HPSACTS_TEST_LCIO_EVENTS})
set_tests_properties(java_propagation_file PROPERTIES ${_skip} SKIP_RETURN_CODE 77 LABELS "propagation;data")
