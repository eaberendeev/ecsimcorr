cmake_minimum_required(VERSION 3.18)

set(CMAKE_CXX_COMPILER "g++")
project(beren3d LANGUAGES CXX)

option(BUILD_TESTS "Build test executables" OFF)
option(USE_TIMERS "Build with flat and tree timers" OFF)
option(ENABLE_COVERAGE "Instrument project for GCC gcov coverage" OFF)
set(USE_MPI "AUTO" CACHE STRING "MPI support: AUTO, ON, OFF")
set(MEMORY_TIMERS_LEVEL 0 CACHE STRING "Level of memory profiling: 0(disable), 1 (*llocators), 2 (+ memcpy, memset)")
set(BEREN_GHOST_CELLS 1 CACHE STRING "Storage ghost layers for the entire simulation")
if(NOT BEREN_GHOST_CELLS MATCHES "^[1-9][0-9]*$" OR BEREN_GHOST_CELLS GREATER 2147483647)
    message(FATAL_ERROR "BEREN_GHOST_CELLS must be a positive int")
endif()
set(BIN_PATH ${PROJECT_BINARY_DIR}/bin)

if(NOT USE_TIMERS AND MEMORY_TIMERS_LEVEL GREATER 0)
    message(FATAL_ERROR "Memory profiling requires USE_TIMERS=ON")
endif()

find_package(OpenMP REQUIRED)

add_library(beren_mpi INTERFACE)
set(BEREN_MPI_ENABLED OFF)
if(USE_MPI STREQUAL "ON")
    find_package(MPI REQUIRED COMPONENTS CXX)
    target_link_libraries(beren_mpi INTERFACE MPI::MPI_CXX)
    target_compile_definitions(beren_mpi INTERFACE BEREN_USE_MPI=1)
    set(BEREN_MPI_ENABLED ON)
elseif(USE_MPI STREQUAL "AUTO")
    find_package(MPI QUIET COMPONENTS CXX)
    if(MPI_CXX_FOUND)
        target_link_libraries(beren_mpi INTERFACE MPI::MPI_CXX)
        target_compile_definitions(beren_mpi INTERFACE BEREN_USE_MPI=1)
        set(BEREN_MPI_ENABLED ON)
        message(STATUS "MPI found: building with MPI support")
    else()
        message(STATUS "MPI not found: building single-rank version")
    endif()
elseif(USE_MPI STREQUAL "OFF")
    message(STATUS "USE_MPI=OFF: building single-rank version")
else()
    message(FATAL_ERROR "USE_MPI must be AUTO, ON, or OFF (got '${USE_MPI}')")
endif()


# These settings apply to every project target, including new tests and tools.
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
add_compile_options(-march=native -Wall -Wextra -fmax-errors=5)
add_compile_definitions(
    $<$<BOOL:${USE_TIMERS}>:USE_TIMERS>
    MEMORY_TIMERS_LEVEL=${MEMORY_TIMERS_LEVEL})
if(ENABLE_COVERAGE)
    if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        message(FATAL_ERROR "ENABLE_COVERAGE currently requires GCC/gcov")
    endif()
    add_compile_options(--coverage -O0)
    add_link_options(--coverage)
endif()

add_library(beren_eigen INTERFACE)
target_include_directories(beren_eigen SYSTEM INTERFACE ${PROJECT_SOURCE_DIR}/3rd_party/eigen)
add_library(beren_json INTERFACE)
target_include_directories(beren_json SYSTEM INTERFACE ${PROJECT_SOURCE_DIR}/3rd_party)

add_subdirectory(core)
add_subdirectory(grid)
add_subdirectory(runtime)
add_subdirectory(utils)
add_subdirectory(config)
add_subdirectory(fields)
add_subdirectory(particles)
add_subdirectory(collisions)
add_subdirectory(coupling)
add_subdirectory(io)
add_subdirectory(simulation)
add_subdirectory(diagnostics)

add_executable(beren3d app/main.cpp)
# OBJECT dependencies supply usage requirements transitively, but their object
# files must be named directly by each executable. Preserve the existing archives.
target_link_libraries(beren3d PRIVATE simulation diagnostics fields particles coupling utils
    simulation_boundaries collisions beren_io beren_runtime configuration beren_mpi)
install(TARGETS beren3d DESTINATION ${BIN_PATH})

if(BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

message(STATUS "Project ${PROJECT_NAME} configured successfully")
message(STATUS "Binary will be installed to: ${BIN_PATH}")
