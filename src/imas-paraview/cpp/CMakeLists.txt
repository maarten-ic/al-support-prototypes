cmake_minimum_required(VERSION 3.16)
project(imas-paraview-prototypes LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(Threads REQUIRED)
find_package(PkgConfig REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C)
find_package(VTK REQUIRED COMPONENTS CommonCore CommonDataModel IOXML IOParallelXML)

# Measure compilation time
set_property(GLOBAL PROPERTY RULE_LAUNCH_COMPILE "${CMAKE_COMMAND} -E time")
set_property(GLOBAL PROPERTY RULE_LAUNCH_LINK "${CMAKE_COMMAND} -E time")

# IMAS C++ (al-cpp) flags come from pkg-config.
pkg_check_modules(AL_CPP REQUIRED IMPORTED_TARGET al-cpp)

# Header-only helpers shared with the rest of the repo (src/helpers).
get_filename_component(HELPERS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../helpers" ABSOLUTE)

# Settings shared by all prototypes.
set(PROTOTYPE_COMPILE_OPTIONS -Wall -Wextra -pthread)
set(VTK_WRITER_LINK_LIBRARIES
  VTK::CommonCore
  VTK::CommonDataModel
  VTK::IOXML
  Threads::Threads
)
# SOLPS writes partitioned collections, which live in IOParallelXML (VTK 9.1).
set(SOLPS_LINK_LIBRARIES ${VTK_WRITER_LINK_LIBRARIES} VTK::IOParallelXML)

# Wall GGDs
add_executable(wall-cpp-imas wall-cpp-imas.cpp)
target_compile_options(wall-cpp-imas PRIVATE ${PROTOTYPE_COMPILE_OPTIONS})
target_link_libraries(wall-cpp-imas PRIVATE PkgConfig::AL_CPP ${VTK_WRITER_LINK_LIBRARIES})

add_executable(wall-cpp-hdf5 wall-cpp-hdf5.cpp)
target_compile_options(wall-cpp-hdf5 PRIVATE ${PROTOTYPE_COMPILE_OPTIONS})
target_include_directories(wall-cpp-hdf5 PRIVATE ${HDF5_INCLUDE_DIRS} ${HELPERS_DIR})
target_link_libraries(wall-cpp-hdf5 PRIVATE ${HDF5_LIBRARIES} ${VTK_WRITER_LINK_LIBRARIES})

# SOLPS (edge_profiles grid subsets with electron temperature)
add_executable(solps-cpp-imas solps-cpp-imas.cpp)
target_compile_options(solps-cpp-imas PRIVATE ${PROTOTYPE_COMPILE_OPTIONS})
target_link_libraries(solps-cpp-imas PRIVATE PkgConfig::AL_CPP ${SOLPS_LINK_LIBRARIES})

add_executable(solps-cpp-hdf5 solps-cpp-hdf5.cpp)
target_compile_options(solps-cpp-hdf5 PRIVATE ${PROTOTYPE_COMPILE_OPTIONS})
target_include_directories(solps-cpp-hdf5 PRIVATE ${HDF5_INCLUDE_DIRS} ${HELPERS_DIR})
target_link_libraries(solps-cpp-hdf5 PRIVATE ${HDF5_LIBRARIES} ${SOLPS_LINK_LIBRARIES})
