cmake_minimum_required(VERSION 3.20)
project(guga_subspace_solver VERSION 1.0.0 LANGUAGES Fortran)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type (Release, Debug, RelWithDebInfo)" FORCE)
endif()

option(GSS_NATIVE "Optimise for the build machine (-march=native -mtune=native)" ON)
option(GSS_ASSERTS "Enable the internal consistency checks (ASSERT) of the GUGA code" OFF)

# BLAS/LAPACK: OpenBLAS by default (it contains LAPACK); set BLA_VENDOR to choose another.
if(NOT DEFINED BLA_VENDOR)
    set(BLA_VENDOR OpenBLAS)
endif()
find_package(LAPACK REQUIRED)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(GSS_FLAGS -ffree-line-length-none)
    set(GSS_FLAGS_RELEASE -O3 -funroll-loops)
    if(GSS_NATIVE)
        list(APPEND GSS_FLAGS_RELEASE -march=native -mtune=native)
    endif()
    set(GSS_FLAGS_DEBUG -O0 -g -fcheck=all -fbacktrace -finit-real=nan -ffpe-trap=invalid,zero,overflow)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    set(GSS_FLAGS)
    set(GSS_FLAGS_RELEASE -O3)
    if(GSS_NATIVE)
        list(APPEND GSS_FLAGS_RELEASE -xHost)
    endif()
    set(GSS_FLAGS_DEBUG -O0 -g -check all -traceback)
endif()

set(GSS_SOURCES
    src/gss_constants.F90
    src/gss_util.F90
    src/gss_system.F90
    src/gss_bits.F90
    src/guga_data.F90
    src/guga_bitRepOps.F90
    src/guga_matrixElements.F90
    src/guga_rdm.F90
    src/slater_condon.F90
    src/guga_subspace_solver.F90
)

add_library(gss STATIC ${GSS_SOURCES})
set_target_properties(gss PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules
                                     Fortran_PREPROCESS ON)
target_include_directories(gss PUBLIC ${CMAKE_SOURCE_DIR}/src ${CMAKE_BINARY_DIR}/modules)
target_compile_options(gss PUBLIC ${GSS_FLAGS} "$<$<CONFIG:Release>:${GSS_FLAGS_RELEASE}>"
                                  "$<$<CONFIG:RelWithDebInfo>:${GSS_FLAGS_RELEASE};-g>"
                                  "$<$<CONFIG:Debug>:${GSS_FLAGS_DEBUG}>")
if(GSS_ASSERTS)
    target_compile_definitions(gss PUBLIC DEBUG_)
endif()
target_link_libraries(gss PUBLIC LAPACK::LAPACK)

add_executable(guga_subspace_solver src/main.F90)
set_target_properties(guga_subspace_solver PROPERTIES Fortran_PREPROCESS ON
                                                      RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
target_link_libraries(guga_subspace_solver PRIVATE gss)

install(TARGETS guga_subspace_solver RUNTIME DESTINATION bin)

include(CTest)
if(BUILD_TESTING)
    add_subdirectory(tests)
endif()
