# HPS material workflow tests (Python; ACTS Geant4 bindings). Nothing is compiled here.
# Needs an ACTS built with -DACTS_BUILD_PLUGIN_GEANT4=ON -DACTS_BUILD_EXAMPLES_GEANT4=ON and an hps-acts build of
# the hpsacts Python module against it, e.g.
#   HPSACTS_ACTS_DIR=../acts-install-v49-lcg110-g4 HPSACTS_BUILD_DIR=$PWD/../build-g4 source ../env.sh
#   cmake -S . -B ../build-material -G Ninja && ctest --test-dir ../build-material --output-on-failure
cmake_minimum_required(VERSION 3.20)
project(hps-acts-material NONE)
find_package(Python 3.10 REQUIRED COMPONENTS Interpreter)
enable_testing()
set(HPSACTS_TOP "${CMAKE_CURRENT_SOURCE_DIR}/..")

# unit tests: lcdd_to_gdml + the whole workflow on a synthetic detector built from the committed Pass2FEE geometry
add_test(NAME material_unit
         COMMAND ${Python_EXECUTABLE} -m pytest -q -p no:cacheprovider ${CMAKE_CURRENT_SOURCE_DIR}/tests
                 --basetemp=${CMAKE_CURRENT_BINARY_DIR}/pytest)
set_tests_properties(material_unit PROPERTIES LABELS "material;unit" TIMEOUT 900)

# data tests: full chain on a real detector (LCDD from the lcsim detector cache, geometry JSON from the exporter)
set(HPSACTS_LCSIM_DETECTORS "${HPSACTS_TOP}/../tools/lcsim-cache/.lcsim/detectors" CACHE PATH
    "lcsim detector cache (LCDD files)")
set(HPSACTS_MATERIAL_EVENTS 20 CACHE STRING "events of 1000 rays per sample in the material data tests")
set(HPSACTS_MATERIAL_SENSOR_EVENTS 5 CACHE STRING
    "events of 1000 rays per sensor in the sensor-aimed sample of the material data tests")
foreach(det HPS_Run2021Pass1_v10-dev_14272)
  add_test(NAME material_${det}
           COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/run_material_mapping.sh ${det}
                   ${HPSACTS_LCSIM_DETECTORS}/${det}/${det}.lcdd ${HPSACTS_TOP}/data/geometry/${det}_geometry.json
                   ${CMAKE_CURRENT_BINARY_DIR}/${det} ${HPSACTS_MATERIAL_EVENTS} 1000 ${HPSACTS_MATERIAL_SENSOR_EVENTS})
  set_tests_properties(material_${det} PROPERTIES SKIP_REGULAR_EXPRESSION "HPSACTS_SKIP" LABELS "material;data"
                       TIMEOUT 1800)
endforeach()

# fixed-geometry test: HPS_Run2021Pass2FEE, LCDD from the hps-java checkout (detector-data), pinned by sha256 so that
# the maps and plots are reproducible; the geometry JSON is the committed one
set(HPSACTS_HPSJAVA_DIR "${HPSACTS_TOP}/../hps-java" CACHE PATH "hps-java checkout (detector-data LCDD files)")
set(HPSACTS_PASS2FEE_LCDD_SHA256 "c7074ec3c74ebf9bc726a5d81adcf7cf277175036b0c34571237dae288bc7a3d" CACHE STRING
    "sha256 of detector-data/detectors/HPS_Run2021Pass2FEE/HPS_Run2021Pass2FEE.lcdd (hps-java a22cc20d9)")
set(det HPS_Run2021Pass2FEE)
add_test(NAME material_${det}
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/run_material_mapping.sh ${det}
                 ${HPSACTS_HPSJAVA_DIR}/detector-data/detectors/${det}/${det}.lcdd
                 ${HPSACTS_TOP}/data/geometry/${det}_geometry.json ${CMAKE_CURRENT_BINARY_DIR}/${det}
                 ${HPSACTS_MATERIAL_EVENTS} 1000 ${HPSACTS_MATERIAL_SENSOR_EVENTS})
set_tests_properties(material_${det} PROPERTIES SKIP_REGULAR_EXPRESSION "HPSACTS_SKIP" LABELS "material;data"
                     TIMEOUT 1800 ENVIRONMENT "HPSACTS_LCDD_SHA256=${HPSACTS_PASS2FEE_LCDD_SHA256}")
