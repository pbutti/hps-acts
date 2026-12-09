cmake_minimum_required(VERSION 3.20)
project(hps-acts LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 23)  # ACTS >= v49 requires C++23
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE RelWithDebInfo)
endif()

find_package(Acts 49 REQUIRED COMPONENTS Core PluginJson)
find_package(nlohmann_json 3.11 REQUIRED)
find_package(LCIO REQUIRED)
find_package(Eigen3 REQUIRED)

# LCIO's config does not always define an imported target
if(NOT TARGET LCIO::lcio)
  add_library(LCIO::lcio INTERFACE IMPORTED)
  target_include_directories(LCIO::lcio INTERFACE ${LCIO_INCLUDE_DIRS})
  target_link_libraries(LCIO::lcio INTERFACE ${LCIO_LIBRARIES})
endif()

enable_testing()
add_subdirectory(src)
add_subdirectory(apps)
add_subdirectory(mapping)
add_subdirectory(tests)
