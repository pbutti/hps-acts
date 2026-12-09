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

foreach(t test_cellid test_mapper_synthetic test_mapper_jsonl test_mapper_lcio)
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
