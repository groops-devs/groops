cmake_minimum_required(VERSION 3.10...3.31)

project(GROOPS LANGUAGES CXX Fortran)

include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-std=legacy>)
endif()
include(sourcesCXX.txt)
include(sourcesF77.txt)
include(sourcesF90.txt)
add_library(groopscore OBJECT ${SOURCES})
target_include_directories(groopscore PUBLIC ${PROJECT_SOURCE_DIR})

# Optional / Feature switches
option(DISABLE_ERFA    "Disable ERFA library" OFF)
option(DISABLE_Z       "Disable zlib compression" OFF)
option(DISABLE_NETCDF  "Disable NetCDF support" OFF)
option(DISABLE_FFTW    "Disable FFTW library" OFF)
option(DISABLE_HWM14   "Disable HWM14 wind model" OFF)
option(DISABLE_NRLMSIS "Disable NRLMSIS thermospheric model" OFF)
option(DISABLE_JB2008  "Disable JB2008 thermospheric model" OFF)
option(DISABLE_IGRF    "Disable IGRF magnetic field model" OFF)
option(DISABLE_IERS    "Disable IERS software routines" OFF)

# Required libraries
find_package(BLAS   REQUIRED)
find_package(LAPACK REQUIRED)
find_package(EXPAT  REQUIRED)

set(BASE_LIBRARIES ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})

if(TARGET EXPAT::EXPAT)
  list(APPEND BASE_LIBRARIES EXPAT::EXPAT)
else()
  if(EXPAT_INCLUDE_DIRS)
    target_include_directories(groopscore PRIVATE ${EXPAT_INCLUDE_DIRS})
  endif()
  list(APPEND BASE_LIBRARIES ${EXPAT_LIBRARIES})
endif()

# =========================================

# Helper for optional library + header pairs
function(groops_optional_lib var_prefix lib_name header_name define_name warn_msg)
  find_library(LIB_${var_prefix} ${lib_name})
  find_path(${var_prefix}_INCLUDE_DIR NAMES ${header_name})
  if(NOT DISABLE_${var_prefix} AND LIB_${var_prefix} AND ${var_prefix}_INCLUDE_DIR)
    target_include_directories(groopscore PRIVATE ${${var_prefix}_INCLUDE_DIR})
    set(BASE_LIBRARIES ${BASE_LIBRARIES} ${LIB_${var_prefix}} PARENT_SCOPE)
  else()
    target_compile_definitions(groopscore PUBLIC ${define_name})
    message(WARNING "${warn_msg}")
  endif()
endfunction()

groops_optional_lib(ERFA   erfa   erfa.h   GROOPS_DISABLE_ERFA
  "ERFA not found or disabled (https://github.com/liberfa). GROOPS cannot compute Earth rotation from IERS EOP files.")
groops_optional_lib(Z      z      zlib.h   GROOPS_DISABLE_Z
  "zlib not found or disabled (https://www.zlib.net). GROOPS cannot read/write compressed *.gz files.")
groops_optional_lib(NETCDF netcdf netcdf.h GROOPS_DISABLE_NETCDF
  "netCDF not found or disabled (https://www.unidata.ucar.edu/software/netcdf). GROOPS cannot convert netCDF *.grd files.")
groops_optional_lib(FFTW   fftw3  fftw3.h  GROOPS_DISABLE_FFTW
  "FFTW not found or disabled (https://www.fftw.org). Skipped.")

# External source toggles
foreach(model IN ITEMS HWM14 NRLMSIS JB2008 IGRF IERS)
  if(DISABLE_${model})
    message(WARNING "${model} will *NOT* be compiled.")
    target_compile_definitions(groopscore PUBLIC GROOPS_DISABLE_${model})
  endif()
endforeach()

# =========================================

# Single-process executable
add_executable(groops ${PROJECT_SOURCE_DIR}/parallel/parallelSingle.cpp $<TARGET_OBJECTS:groopscore>)
target_include_directories(groops PRIVATE ${PROJECT_SOURCE_DIR})
target_link_libraries(groops PRIVATE ${BASE_LIBRARIES})
install(TARGETS groops RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# =========================================

# MPI executable
find_package(MPI COMPONENTS CXX)
if(MPI_FOUND)
  add_executable(groopsMPI ${PROJECT_SOURCE_DIR}/parallel/parallelCluster.cpp $<TARGET_OBJECTS:groopscore>)
  target_include_directories(groopsMPI PRIVATE ${PROJECT_SOURCE_DIR})
  target_link_libraries(groopsMPI PRIVATE ${BASE_LIBRARIES})

  if(TARGET MPI::MPI_CXX)
    target_link_libraries(groopsMPI PRIVATE MPI::MPI_CXX)
  else()
    if(MPI_CXX_INCLUDE_PATH)
      target_include_directories(groopsMPI PRIVATE ${MPI_CXX_INCLUDE_PATH})
    endif()
    if(MPI_COMPILE_FLAGS)
      separate_arguments(MPI_COMPILE_FLAGS_LIST NATIVE_COMMAND "${MPI_COMPILE_FLAGS}")
      target_compile_options(groopsMPI PRIVATE ${MPI_COMPILE_FLAGS_LIST})
    endif()
    target_link_libraries(groopsMPI PRIVATE ${MPI_CXX_LIBRARIES})
    if(MPI_LINK_FLAGS)
      separate_arguments(MPI_LINK_FLAGS_LIST NATIVE_COMMAND "${MPI_LINK_FLAGS}")
      target_link_options(groopsMPI PRIVATE ${MPI_LINK_FLAGS_LIST})
    endif()
  endif()
  install(TARGETS groopsMPI RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
else()
  message(WARNING "A GROOPS executable for MPI parallel computing will *NOT* be created.")
endif()

# =========================================
