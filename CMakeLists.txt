cmake_minimum_required(VERSION 3.21)
project(sdf_budget_lab VERSION 0.1.0 LANGUAGES CXX)

option(SDF_WITH_CGAL "Build exact mesh-distance reference" ON)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

function(sdf_enable_warnings target)
  if(MSVC)
    target_compile_options(${target} PRIVATE /W4 /permissive-)
  elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
endfunction()

add_library(sdf_core
  src/core/allocation.cpp
  src/core/brick.cpp
  src/core/brick_reader.cpp
  src/core/brick_lattice.cpp
  src/core/brick_surface.cpp
  src/core/brick_topology.cpp
  src/core/brick_solver.cpp
  src/core/field.cpp
  src/core/metrics.cpp
  src/core/oracle.cpp
  src/core/precision.cpp
  src/core/sparse_precision.cpp
  src/core/query_batch.cpp
  src/core/robust.cpp
  src/core/surface.cpp
  src/core/tail.cpp
)
target_include_directories(sdf_core PUBLIC include)
sdf_enable_warnings(sdf_core)
# The inline interpolator and SIMD paths must round each product before adding it.
# Apply this to consumers of the headers too, even when FMA is enabled by default.
# Explicit FMA intrinsics in the quantized decoders are unaffected.
if(NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(sdf_core PUBLIC -ffp-contract=off)
endif()

# Keep batch dispatch portable. Only the SIMD implementation gets ISA-specific flags.
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(AMD64|amd64|x86_64|x64)$" AND
   (MSVC OR CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang"))
  target_sources(sdf_core PRIVATE src/core/precision_avx2.cpp)
  set_source_files_properties(src/core/query_batch.cpp PROPERTIES
    COMPILE_DEFINITIONS "SDF_BATCH_AVX2=1")
  if(MSVC)
    set_source_files_properties(src/core/precision_avx2.cpp PROPERTIES
      COMPILE_OPTIONS "/arch:AVX2;/fp:precise")
  else()
    set_source_files_properties(src/core/precision_avx2.cpp PROPERTIES
      COMPILE_OPTIONS "-mavx2;-mfma")
  endif()
endif()

if(SDF_WITH_CGAL)
  find_package(CGAL 5.6 REQUIRED)
  target_sources(sdf_core PRIVATE src/core/mesh_oracle.cpp src/core/mesh_oracle_fast.cpp)
  target_link_libraries(sdf_core PUBLIC CGAL::CGAL)
  target_compile_definitions(sdf_core PUBLIC SDF_WITH_CGAL=1)
endif()

find_path(SDF_BOOST_HEADERS NAMES boost/multiprecision/cpp_int.hpp REQUIRED)
add_library(sdf_compact
  src/compact/compact_mesh.cpp
  src/compact/compact_query.cpp
  src/compact/compact_surface.cpp
  src/compact/compact_validation.cpp
)
target_include_directories(sdf_compact SYSTEM PRIVATE "${SDF_BOOST_HEADERS}")
target_link_libraries(sdf_compact PUBLIC sdf_core)
sdf_enable_warnings(sdf_compact)
if(MSVC)
  target_compile_options(sdf_compact PRIVATE /fp:strict)
else()
  target_compile_options(sdf_compact PRIVATE -ffp-contract=off)
endif()

function(sdf_executable target source library)
  add_executable(${target} ${source})
  target_link_libraries(${target} PRIVATE ${library})
  sdf_enable_warnings(${target})
endfunction()

function(sdf_benchmark target source)
  sdf_executable(${target} src/apps/${source} sdf_core)
  target_compile_definitions(${target} PRIVATE SDF_BUILD_CONFIGURATION="$<CONFIG>")
endfunction()

sdf_benchmark(sdf_bench benchmark.cpp)
sdf_executable(sdf_demo_export src/apps/demo_export.cpp sdf_core)
sdf_executable(sdf_ray_export src/apps/ray_export.cpp sdf_core)
target_compile_definitions(sdf_demo_export PRIVATE
  SDF_TOOLCHAIN="${CMAKE_SYSTEM_NAME} ${CMAKE_SYSTEM_PROCESSOR} ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
sdf_benchmark(sdf_cpu_bench cpu_benchmark.cpp)
target_compile_definitions(sdf_cpu_bench PRIVATE
  SDF_COMPILER="${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
  SDF_CGAL=$<BOOL:${SDF_WITH_CGAL}>)
sdf_benchmark(sdf_allocation_bench allocation_benchmark.cpp)
sdf_benchmark(sdf_allocation_bounds_bench allocation_bounds_bench.cpp)
sdf_benchmark(sdf_precision_bench precision_benchmark.cpp)
sdf_benchmark(sdf_tail_bench tail_benchmark.cpp)
sdf_benchmark(sdf_pareto_bench pareto_benchmark.cpp)
sdf_benchmark(sdf_robust_bench robust_benchmark.cpp)
sdf_benchmark(sdf_variance_bench variance_benchmark.cpp)
sdf_benchmark(sdf_distortion_bench distortion_benchmark.cpp)
sdf_benchmark(sdf_refinement_bench refinement_benchmark.cpp)
sdf_benchmark(sdf_fidelity_bench fidelity_benchmark.cpp)
sdf_benchmark(sdf_brick_bench brick_benchmark.cpp)
sdf_benchmark(sdf_brick_continuity brick_continuity.cpp)
sdf_benchmark(sdf_brick_speed brick_speed.cpp)
sdf_benchmark(sdf_brick_gradients brick_gradients.cpp)
sdf_benchmark(sdf_brick_meshing brick_meshing.cpp)
sdf_benchmark(sdf_brick_topology brick_topology.cpp)
sdf_benchmark(sdf_brick_diagonals brick_diagonals.cpp)
find_package(Threads REQUIRED)
target_link_libraries(sdf_brick_bench PRIVATE Threads::Threads)
target_link_libraries(sdf_brick_continuity PRIVATE Threads::Threads)

add_library(sdf_generalization_driver STATIC
  src/apps/generalization_driver.cpp
  src/apps/generalization_rays.cpp
)
target_link_libraries(sdf_generalization_driver PUBLIC sdf_core)
target_compile_definitions(sdf_generalization_driver PRIVATE SDF_BUILD_CONFIGURATION="$<CONFIG>")
sdf_enable_warnings(sdf_generalization_driver)
sdf_executable(sdf_generalization_bench src/apps/generalization_benchmark.cpp sdf_generalization_driver)
sdf_executable(sdf_generalization_v2_baseline src/apps/generalization_v2_baseline.cpp sdf_generalization_driver)
sdf_executable(sdf_generalization_v2_diagnostic src/apps/generalization_v2_diagnostic.cpp sdf_core)
sdf_executable(sdf_compact_bench src/apps/compact_benchmark.cpp sdf_compact)
if(WIN32)
  target_link_libraries(sdf_compact_bench PRIVATE psapi)
  target_link_libraries(sdf_generalization_v2_diagnostic PRIVATE psapi)
endif()

# Optional, header-only outside baseline. No fetch or link dependency for sdf_core.
set(SDF_NANOVDB_INCLUDE "" CACHE PATH "Directory containing nanovdb/NanoVDB.h")
if(SDF_NANOVDB_INCLUDE)
  find_package(Threads REQUIRED)
  sdf_benchmark(sdf_nanovdb_bench nanovdb_benchmark.cpp)
  sdf_benchmark(sdf_fair_bench fair_benchmark.cpp)
  function(sdf_nano_target target)
    target_include_directories(${target} SYSTEM PRIVATE "${SDF_NANOVDB_INCLUDE}")
    target_link_libraries(${target} PRIVATE Threads::Threads)
  endfunction()
  sdf_nano_target(sdf_nanovdb_bench)
  sdf_nano_target(sdf_fair_bench)
  sdf_benchmark(sdf_guarded_bench guarded_benchmark.cpp)
  sdf_nano_target(sdf_guarded_bench)
endif()

include(CTest)
if(BUILD_TESTING)
  if(TARGET sdf_nanovdb_bench)
    add_test(NAME sdf_nanovdb_correctness COMMAND sdf_nanovdb_bench --check)
    sdf_executable(sdf_fair_tests tests/test_fair.cpp sdf_core)
    target_include_directories(sdf_fair_tests PRIVATE src/apps)
    sdf_nano_target(sdf_fair_tests)
    add_test(NAME sdf_fair_correctness COMMAND sdf_fair_tests)
  endif()
  function(sdf_test target source library test_name)
    sdf_executable(${target} tests/${source} ${library})
    add_test(NAME ${test_name} COMMAND ${target} ${ARGN})
  endfunction()

  sdf_test(sdf_tests test_core.cpp sdf_core sdf_correctness "${CMAKE_CURRENT_SOURCE_DIR}/fixtures")
  sdf_test(sdf_allocation_tests test_allocation.cpp sdf_core sdf_allocation_correctness)
  sdf_test(sdf_precision_tests test_precision.cpp sdf_core sdf_precision_correctness)
  sdf_test(sdf_brick_tests test_brick.cpp sdf_core sdf_brick_correctness)
  sdf_test(sdf_brick_surface_tests test_brick_surface.cpp sdf_core sdf_brick_surface_correctness)
  sdf_test(sdf_brick_topology_tests test_brick_topology.cpp sdf_core sdf_brick_topology_correctness)
  sdf_test(sdf_brick_solver_tests test_brick_solver.cpp sdf_core sdf_brick_solver_correctness)
  sdf_test(sdf_brick_grid_tests test_brick_grid.cpp sdf_core sdf_brick_grid_correctness)
  target_include_directories(sdf_brick_grid_tests PRIVATE src/apps)
  sdf_test(sdf_tail_tests test_tail.cpp sdf_core sdf_tail_correctness)
  sdf_test(sdf_robust_tests test_robust.cpp sdf_core sdf_robust_correctness)
  sdf_test(sdf_generalization_tests test_generalization.cpp sdf_core sdf_generalization_correctness)
  sdf_test(sdf_ray_tests test_ray.cpp sdf_core sdf_segmented_ray_correctness)
  sdf_test(sdf_compact_tests test_compact.cpp sdf_compact sdf_compact_mesh_correctness)
endif()
