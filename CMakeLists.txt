# Monte Carlo charge distribution simulator: Fortran and/or C++.
# Requires: HDF5 (Fortran component only if building Fortran), OpenMP, C compiler for xdrfile.
#
# Created by Veselin Kolev <vesso.kolev@gmail.com>, <kolev@usc.edu>
# Version: 20260131
# Licence: GPLv2
#
# Out-of-source build (recommended):
#   mkdir build && cd build
#   cmake .. -DCMAKE_BUILD_TYPE=Release
#   cmake --build .
#
# Build only one language:
#   cmake .. -DBUILD_FORTRAN=OFF   # C++ only (main_cpp)
#   cmake .. -DBUILD_CPP=OFF       # Fortran only (main)
#   (default: both ON)
#
# If HDF5 is from conda/venv:
#   cmake .. -DCMAKE_PREFIX_PATH=$CONDA_PREFIX
#
cmake_minimum_required(VERSION 3.16)

option(BUILD_FORTRAN "Build Fortran executable (main)" ON)
option(BUILD_CPP "Build C++ executable (main_cpp)" ON)

if(NOT BUILD_FORTRAN AND NOT BUILD_CPP)
  message(FATAL_ERROR "At least one of BUILD_FORTRAN or BUILD_CPP must be ON")
endif()

set(LANGUAGES C)
if(BUILD_CPP)
  list(APPEND LANGUAGES CXX)
endif()
if(BUILD_FORTRAN)
  list(APPEND LANGUAGES Fortran)
endif()
project(mc_sim LANGUAGES ${LANGUAGES}
  VERSION 2026.01.31
  DESCRIPTION "Monte Carlo charge distribution simulator (Fortran/C++)")

# -----------------------------------------------------------------------------
# Dependencies
# -----------------------------------------------------------------------------
find_package(OpenMP REQUIRED)

if(BUILD_FORTRAN)
  find_package(HDF5 REQUIRED COMPONENTS Fortran)
else()
  find_package(HDF5 REQUIRED)
endif()

# -----------------------------------------------------------------------------
# xdrfile (C library; shared by Fortran and C++)
# -----------------------------------------------------------------------------
set(XDRFILE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/xdrfile-1.1.4)
add_library(xdrfile STATIC
  ${XDRFILE_DIR}/src/xdrfile.c
  ${XDRFILE_DIR}/src/xdrfile_xtc.c
  ${XDRFILE_DIR}/src/xdrfile_trr.c
)
target_include_directories(xdrfile PUBLIC ${XDRFILE_DIR}/include)
target_compile_options(xdrfile PRIVATE $<IF:$<STREQUAL:${CMAKE_BUILD_TYPE},Release>,-O3,-O2>)

# -----------------------------------------------------------------------------
# Fortran executable (main)
# -----------------------------------------------------------------------------
if(BUILD_FORTRAN)
  set(CMAKE_Fortran_STANDARD 2008)
  set(FORTRAN_DIR ${CMAKE_CURRENT_SOURCE_DIR}/fortran)
  set(FORTRAN_SOURCES
    ${FORTRAN_DIR}/mod_types.f90
    ${FORTRAN_DIR}/mod_hdf5.f90
    ${FORTRAN_DIR}/mod_energy.f90
    ${FORTRAN_DIR}/mod_hist.f90
    ${FORTRAN_DIR}/xdrfort/xdr.F90
    ${FORTRAN_DIR}/main.f90
  )
  add_executable(main ${FORTRAN_SOURCES})
  target_include_directories(main PRIVATE
    ${FORTRAN_DIR}/xdrfort
    ${XDRFILE_DIR}/include
    ${HDF5_INCLUDE_DIRS}
    ${HDF5_Fortran_INCLUDE_DIRS}
    ${HDF5_Fortran_INCLUDE_DIR}
  )
  target_link_libraries(main PRIVATE
    xdrfile
    ${HDF5_Fortran_LIBRARIES}
    OpenMP::OpenMP_Fortran
  )
  set_target_properties(main PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR})
  if(CMAKE_BUILD_TYPE STREQUAL "Release")
    target_compile_options(main PRIVATE
      $<$<COMPILE_LANGUAGE:Fortran>:-O3 -fipa-pta -fipa-profile -fipa-pure-const -ffast-math -finline-functions -fipa-reference>
    )
  endif()
endif()

# -----------------------------------------------------------------------------
# C++ executable (main_cpp)
# -----------------------------------------------------------------------------
if(BUILD_CPP)
  set(CMAKE_CXX_STANDARD 17)
  set(CPP_DIR ${CMAKE_CURRENT_SOURCE_DIR}/cpp)
  add_executable(main_cpp
    ${CPP_DIR}/main.cpp
    ${CPP_DIR}/energy.cpp
    ${CPP_DIR}/hist.cpp
    ${CPP_DIR}/hdf5_io.cpp
    ${CPP_DIR}/xtc_writer.cpp
  )
  target_include_directories(main_cpp PRIVATE ${CPP_DIR} ${XDRFILE_DIR}/include ${HDF5_INCLUDE_DIRS})
  target_link_libraries(main_cpp PRIVATE xdrfile ${HDF5_LIBRARIES} OpenMP::OpenMP_CXX)
  if(CMAKE_BUILD_TYPE STREQUAL "Release")
    target_compile_options(main_cpp PRIVATE -O3 -Wall)
  endif()
endif()

# Optional: LTO (CMAKE_INTERPROCEDURAL_OPTIMIZATION=ON), gold linker (-DCMAKE_EXE_LINKER_FLAGS="-fuse-ld=gold")
