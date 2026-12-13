# hpsacts Python package: python/hpsacts/__init__.py + the pybind11 module _hpsacts, assembled in
# ${CMAKE_BINARY_DIR}/python/hpsacts so that PYTHONPATH=${CMAKE_BINARY_DIR}/python gives `import hpsacts`
# (env.sh: HPSACTS_BUILD_DIR, default build-lcg110).
set(HPSACTS_PYTHON_DIR ${CMAKE_BINARY_DIR}/python)

# Self-contained python tests (2026-12-12): the tests must run under bare `ctest`, without a
# sourced LCG/ACTS environment. Three things are needed beyond the ambient environment, all
# known at configure time:
#   1. the hpsacts package dir (always; this build's python/),
#   2. the ACTS Python bindings (import acts): <ACTS install>/python,
#   3. the toolchain runtime: the shared libraries of the ACTS bindings need the libstdc++ of
#      the compiler that built them; its directory comes from
#      `$CXX -print-file-name=libstdc++.so.6` (bare name = system compiler: nothing to add).
# Everything else (ACTS/ROOT/LCIO libs) is resolved by the build/install RPATHs.
set(HPSACTS_TEST_ENV_MOD "PYTHONPATH=path_list_prepend:${HPSACTS_PYTHON_DIR}")
if(EXISTS "${HPSACTS_ACTS_PREFIX}/python")
  list(APPEND HPSACTS_TEST_ENV_MOD
       "PYTHONPATH=path_list_prepend:${HPSACTS_ACTS_PREFIX}/python")
endif()
execute_process(COMMAND ${CMAKE_CXX_COMPILER} -print-file-name=libstdc++.so.6
                OUTPUT_VARIABLE _HPSACTS_LIBSTDCXX OUTPUT_STRIP_TRAILING_WHITESPACE)
if(_HPSACTS_LIBSTDCXX MATCHES "^/.+")
  get_filename_component(_HPSACTS_LIBSTDCXX_DIR "${_HPSACTS_LIBSTDCXX}" DIRECTORY)
  # -print-file-name returns a libgcc-internal path with .. segments: normalize it
  get_filename_component(_HPSACTS_LIBSTDCXX_DIR "${_HPSACTS_LIBSTDCXX_DIR}" REALPATH)
  list(APPEND HPSACTS_TEST_ENV_MOD
       "LD_LIBRARY_PATH=path_list_prepend:${_HPSACTS_LIBSTDCXX_DIR}")
  message(STATUS "python tests: toolchain runtime on the test LD_LIBRARY_PATH: ${_HPSACTS_LIBSTDCXX_DIR}")
else()
  message(STATUS "python tests: system libstdc++, no LD_LIBRARY_PATH addition needed")
endif()

pybind11_add_module(hpsacts_python
  src/HpsActsModule.cxx
  src/GeometryBindings.cxx
  src/FieldBindings.cxx
  src/AlgorithmBindings.cxx
  src/ReaderBindings.cxx
  src/RefitBindings.cxx)
set_target_properties(hpsacts_python PROPERTIES
  OUTPUT_NAME _hpsacts
  LIBRARY_OUTPUT_DIRECTORY ${HPSACTS_PYTHON_DIR}/hpsacts)
target_link_libraries(hpsacts_python PRIVATE
  hpsacts
  hpsacts_algorithms
  ActsExamples::Framework
  ActsPython::Utilities
  Acts::Core
  Boost::headers)  # ActsPython/Utilities/Macros.hpp uses Boost.Preprocessor
# ActsPython/Utilities headers are installed next to the Acts headers (Acts::Core include dir); state it anyway
target_include_directories(hpsacts_python PRIVATE ${HPSACTS_ACTS_PREFIX}/include)

# pure-Python part of the package
configure_file(hpsacts/__init__.py ${HPSACTS_PYTHON_DIR}/hpsacts/__init__.py COPYONLY)

install(TARGETS hpsacts_python LIBRARY DESTINATION python/hpsacts)
install(FILES hpsacts/__init__.py DESTINATION python/hpsacts)

# Smoke test: geometry + field from Python, and a Sequencer with the trivial algorithm
set(_geo ${PROJECT_SOURCE_DIR}/data/geometry)
add_test(NAME python_smoke_sequencer
         COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/smoke_sequencer.py
                 --geometry ${_geo}/HPS_Run2021Pass2FEE_geometry.json
                 --fieldmap ${PROJECT_SOURCE_DIR}/data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat
                 --geometry-check $<TARGET_FILE:geometry_check>
                 --events 25)
set_tests_properties(python_smoke_sequencer PROPERTIES
  LABELS python
  ENVIRONMENT_MODIFICATION "${HPSACTS_TEST_ENV_MOD}"
  PASS_REGULAR_EXPRESSION "SMOKE TEST PASSED"
  FAIL_REGULAR_EXPRESSION "FAIL:")

# LCIO reader chain on the hps-java recon file: HpsLcioReader -> HpsLcioCheckAlgorithm, totals checked.
# Needs the patched LCIO at runtime (env.sh puts it first on LD_LIBRARY_PATH); a data test, so it is
# skipped when the slcio is missing (the chain prints HPSACTS_SKIP).
add_test(NAME python_lcio_reader
         COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/chains/lcio_reader.py
                 --input ${HPSACTS_TEST_SLCIO})
set_tests_properties(python_lcio_reader PROPERTIES
  LABELS "python;data"
  ENVIRONMENT_MODIFICATION "${HPSACTS_TEST_ENV_MOD}"
  SKIP_REGULAR_EXPRESSION "HPSACTS_SKIP"
  PASS_REGULAR_EXPRESSION "LCIO READER CHAIN PASSED"
  FAIL_REGULAR_EXPRESSION "FAIL:")

# The refit chain on the hps-java recon file: reader + HpsMeasurementMaker + HpsProtoTrackCreator
# (truth) + the stock TrackFittingAlgorithm (ACTS Kalman) + the printed truth/Java validation.
# Whole file: the expected numbers are the measured ones (see the status log, 2026-12-10):
# 4647 truth proto tracks, 18 seeding failures (soft secondaries), 4646 fitted, 4430 Java comparisons.
add_test(NAME python_refit_chain
         COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/chains/hps_refit_chain.py
                 --input ${HPSACTS_TEST_SLCIO}
                 --geometry ${PROJECT_SOURCE_DIR}/data/geometry/HPS_Run2021Pass1_v10-dev_14272_geometry.json
                 --fieldmap ${PROJECT_SOURCE_DIR}/data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat
                 --expected-proto-tracks 4647 --expected-seed-failures 18
                 --expected-fitted-tracks 4646 --expected-java-compared 4430)
set_tests_properties(python_refit_chain PROPERTIES
  LABELS "python;data"
  ENVIRONMENT_MODIFICATION "${HPSACTS_TEST_ENV_MOD}"
  SKIP_REGULAR_EXPRESSION "HPSACTS_SKIP"
  PASS_REGULAR_EXPRESSION "HPS REFIT CHAIN PASSED"
  FAIL_REGULAR_EXPRESSION "FAIL:")

# The same chain over the first 100 events (fast variant with the same expected-number pattern).
add_test(NAME python_truth_refit_chain
         COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/chains/hps_refit_chain.py
                 --input ${HPSACTS_TEST_SLCIO}
                 --geometry ${PROJECT_SOURCE_DIR}/data/geometry/HPS_Run2021Pass1_v10-dev_14272_geometry.json
                 --fieldmap ${PROJECT_SOURCE_DIR}/data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat
                 --events 100
                 --expected-proto-tracks 99 --expected-seed-failures 1
                 --expected-fitted-tracks 99 --expected-java-compared 97)
set_tests_properties(python_truth_refit_chain PROPERTIES
  LABELS "python;data"
  ENVIRONMENT_MODIFICATION "${HPSACTS_TEST_ENV_MOD}"
  SKIP_REGULAR_EXPRESSION "HPSACTS_SKIP"
  PASS_REGULAR_EXPRESSION "HPS REFIT CHAIN PASSED"
  FAIL_REGULAR_EXPRESSION "FAIL:")

# The standing monitoring test (plan section 3b, Component 6): the refit chain with
# HpsFitComparisonWriter (ROOT trees + JSON summary) over the first 200 events, then the JSON
# checked against the committed expectations (tests/monitoring_expectations.json: exact counts,
# loose pull/chi2/residual tolerances, the w-residual geometry consistency at 1e-9).
add_test(NAME python_monitoring_chain
         COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/monitoring_chain_test.py
                 --input ${HPSACTS_TEST_SLCIO}
                 --geometry ${PROJECT_SOURCE_DIR}/data/geometry/HPS_Run2021Pass1_v10-dev_14272_geometry.json
                 --fieldmap ${PROJECT_SOURCE_DIR}/data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat
                 --events 200
                 --monitoring ${CMAKE_CURRENT_BINARY_DIR}/monitoring_test/hps_refit_monitoring.root
                 --expectations ${CMAKE_CURRENT_SOURCE_DIR}/tests/monitoring_expectations.json)
set_tests_properties(python_monitoring_chain PROPERTIES
  LABELS "python;data"
  ENVIRONMENT_MODIFICATION "${HPSACTS_TEST_ENV_MOD}"
  SKIP_REGULAR_EXPRESSION "HPSACTS_SKIP"
  PASS_REGULAR_EXPRESSION "MONITORING TEST PASSED"
  FAIL_REGULAR_EXPRESSION "FAIL:")

# The java-source refit chain (plan section 3b, `java` source, 2026-12-12): refit the tracks
# hps-java actually produces, with exactly Java's hit content, seeded from the track's own
# AtPerigee TrackState. Same runner, own expectations (tests/java_refit_expectations.json):
# the java-source invariants are exact (nProtoTracks = KalmanFullTracks count, nFitFailures = 0,
# nHitsMismatchJava = 0: the fitted ACTS track carries exactly the Java track's hits) and the
# ACTS-Java agreement is far tighter than the truth chain's (both fitters see the same hits).
add_test(NAME python_java_refit_chain
         COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/monitoring_chain_test.py
                 --input ${HPSACTS_TEST_SLCIO}
                 --geometry ${PROJECT_SOURCE_DIR}/data/geometry/HPS_Run2021Pass1_v10-dev_14272_geometry.json
                 --fieldmap ${PROJECT_SOURCE_DIR}/data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat
                 --events 200
                 --monitoring ${CMAKE_CURRENT_BINARY_DIR}/monitoring_test/java_refit_monitoring.root
                 --expectations ${CMAKE_CURRENT_SOURCE_DIR}/tests/java_refit_expectations.json)
set_tests_properties(python_java_refit_chain PROPERTIES
  LABELS "python;data"
  ENVIRONMENT_MODIFICATION "${HPSACTS_TEST_ENV_MOD}"
  SKIP_REGULAR_EXPRESSION "HPSACTS_SKIP"
  PASS_REGULAR_EXPRESSION "MONITORING TEST PASSED"
  FAIL_REGULAR_EXPRESSION "FAIL:")
