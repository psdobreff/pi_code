cmake_minimum_required(VERSION 3.16)
include(${CMAKE_CURRENT_LIST_DIR}/cmake/brew-gcc16.cmake)
project(monte_carlo_pi
    DESCRIPTION "Monte Carlo pi estimators in C++ and Fortran"
    LANGUAGES NONE)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
        Debug Release RelWithDebInfo MinSizeRel)
endif()

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Arguments passed to both estimators by the run targets, e.g.
# -DPI_ARGS="100000000;42" for 1e8 samples with seed 42.
set(PI_ARGS "" CACHE STRING "Arguments ([total_samples [seed]]) for the run targets")

# Build whichever languages have a working compiler.
include(CheckLanguage)

set(run_targets)

check_language(CXX)
if(CMAKE_CXX_COMPILER)
    enable_language(CXX)
    find_package(OpenMP REQUIRED COMPONENTS CXX)

    add_executable(monte_carlo_pi_cpp monte_carlo_pi.cpp)
    target_compile_features(monte_carlo_pi_cpp PRIVATE cxx_std_17)
    set_target_properties(monte_carlo_pi_cpp PROPERTIES CXX_EXTENSIONS OFF)
    target_compile_options(monte_carlo_pi_cpp PRIVATE
        $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>)
    target_link_libraries(monte_carlo_pi_cpp PRIVATE OpenMP::OpenMP_CXX)

    add_custom_target(run_cpp
        COMMAND monte_carlo_pi_cpp ${PI_ARGS}
        DEPENDS monte_carlo_pi_cpp
        USES_TERMINAL)
    list(APPEND run_targets run_cpp)
else()
    message(STATUS "No C++ compiler found; skipping that version")
endif()

check_language(Fortran)
if(CMAKE_Fortran_COMPILER)
    enable_language(Fortran)
    find_package(OpenMP REQUIRED COMPONENTS Fortran)

    # SplitMix64 relies on 64-bit integer arithmetic wrapping modulo 2**64,
    # so signed overflow must wrap (-fwrapv).
    add_executable(monte_carlo_pi_f monte_carlo_pi.f90)
    target_compile_options(monte_carlo_pi_f PRIVATE
        $<$<Fortran_COMPILER_ID:GNU>:-std=f2008 -fwrapv -Wall -Wextra>)
    target_link_libraries(monte_carlo_pi_f PRIVATE OpenMP::OpenMP_Fortran)

    add_custom_target(run_fortran
        COMMAND monte_carlo_pi_f ${PI_ARGS}
        DEPENDS monte_carlo_pi_f
        USES_TERMINAL)
    list(APPEND run_targets run_fortran)
else()
    message(STATUS "No Fortran compiler found; skipping that version")
endif()

if(NOT run_targets)
    message(FATAL_ERROR "Neither a C++ nor a Fortran compiler was found")
endif()

add_custom_target(run DEPENDS ${run_targets})
