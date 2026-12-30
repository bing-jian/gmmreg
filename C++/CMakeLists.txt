cmake_minimum_required(VERSION 3.14...3.28)
project(GMMREG LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE AND NOT WIN32)
  message(STATUS "Setting build type to 'Release' as none was specified.")
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build." FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
               "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

# -ffast-math lets the compiler reorder floating-point sums, which is what the
# vectorized loops need: without it registration is 1.4-1.8x slower.
# -fno-finite-math-only keeps infinities and NaNs meaningful, so std::isfinite
# and NaN checks work; it costs no measurable time.
set(CMAKE_CXX_FLAGS
    "${CMAKE_CXX_FLAGS} -ffast-math -fno-finite-math-only -msse4.2")

if(WIN32)
  add_definitions(-DWIN32 -D_CRT_SECURE_NO_DEPRECATE -D_CRT_NONSTDC_NO_DEPRECATE)
endif()

# VXL: set VXL_DIR to its build or install tree if CMake does not find it.
find_package(VXL)
if(VXL_FOUND)
  include(${VXL_CMAKE_DIR}/UseVXL.cmake)
endif()

# Eigen (header-only). An installed Eigen 3.4 or newer is used when CMake finds
# one (e.g. apt's libeigen3-dev); otherwise Eigen 3.4.1 is downloaded at
# configure time, checked against its SHA-256.
find_package(Eigen3 3.4 QUIET NO_MODULE)
if(TARGET Eigen3::Eigen)
  get_target_property(GMMREG_EIGEN_INCLUDE_DIR Eigen3::Eigen
                      INTERFACE_INCLUDE_DIRECTORIES)
  message(STATUS "Using Eigen ${Eigen3_VERSION} from ${GMMREG_EIGEN_INCLUDE_DIR}")
else()
  include(FetchContent)
  # Only the headers are needed: SOURCE_SUBDIR points at a directory with no
  # CMakeLists.txt, so Eigen's own project (tests, docs) is not configured.
  FetchContent_Declare(eigen
      URL https://gitlab.com/libeigen/eigen/-/archive/3.4.1/eigen-3.4.1.tar.gz
      URL_HASH SHA256=b93c667d1b69265cdb4d9f30ec21f8facbbe8b307cf34c0b9942834c6d4fdbe2
      SOURCE_SUBDIR headers-only
  )
  FetchContent_MakeAvailable(eigen)
  set(GMMREG_EIGEN_INCLUDE_DIR ${eigen_SOURCE_DIR})
  message(STATUS "Using downloaded Eigen 3.4.1 from ${GMMREG_EIGEN_INCLUDE_DIR}")
endif()
include_directories(SYSTEM ${GMMREG_EIGEN_INCLUDE_DIR})
# Eigen's own OpenMP matrix product gives thread-count-dependent results; keep
# gmmreg's independent of OMP_NUM_THREADS (see gmmreg/utils/eigen_types.h).
add_compile_definitions(EIGEN_DONT_PARALLELIZE)

find_package(OpenMP)
if(OPENMP_FOUND)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
  set(CMAKE_EXE_LINKER_FLAGS
      "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()

# Every include is written from this directory: "gmmreg/...", "golden/...",
# "third_party/...".
include_directories(${CMAKE_CURRENT_SOURCE_DIR} ${VXL_VNL_INCLUDE_DIR})

option(BUILD_API_SHARED "Build the gmmreg_api library shared." OFF)
if(BUILD_API_SHARED)
  set(API_LIBRARY_TYPE SHARED)
else()
  set(API_LIBRARY_TYPE STATIC)
endif()

# ---------------------------------------------------------------------------
# Libraries
# ---------------------------------------------------------------------------

# The compiled (non-template) utilities. The rest of gmmreg/utils is
# header-only.
add_library(gmmreg_utils STATIC
    gmmreg/utils/config.cc
    gmmreg/utils/json_utils.cc
    gmmreg/utils/misc_utils.cc
    gmmreg/utils/normalization_utils.cc
    gmmreg/utils/transform_utils.cc
)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # Keeps its sums in index order (see normalization_utils.h).
  set_source_files_properties(gmmreg/utils/normalization_utils.cc
      PROPERTIES COMPILE_OPTIONS "-fno-fast-math")
endif()

# HashGrid's vectorized inner loop (gmmreg/utils/grid_kernel.h). Only this
# file is built for AVX2 and FMA; the rest stays SSE4.2, and the kernel is used
# only on CPUs that have both. On other compilers or processors the file is
# empty and HashGrid keeps its scalar loop.
add_library(gmmreg_grid_kernel STATIC gmmreg/utils/grid_kernel_avx2.cc)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$" AND
   CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(gmmreg_grid_kernel PRIVATE -mavx2 -mfma)
  target_compile_definitions(gmmreg_grid_kernel PUBLIC GMMREG_HAVE_AVX2_KERNEL)
endif()

# Optional GPU path for the Gauss transforms (the `gpu` config key; see
# gmmreg/cuda/gauss_transform_cuda.h). Off by default: then the stub is built,
# and `gpu = 1` falls back to the CPU. Needs the CUDA toolkit, e.g. the image
# from Dockerfile.builder-cuda. CMAKE_CUDA_ARCHITECTURES defaults to 75
# (Turing, e.g. RTX 2080 Ti); pass your GPU's, or "native".
option(GMMREG_USE_CUDA "Build the CUDA path for the Gauss transforms" OFF)
if(GMMREG_USE_CUDA)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES 75)
  endif()
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  add_library(gmmreg_gpu STATIC gmmreg/cuda/gauss_transform_cuda.cu)
  target_link_libraries(gmmreg_gpu PUBLIC CUDA::cudart_static)
  target_compile_definitions(gmmreg_gpu PUBLIC GMMREG_HAVE_CUDA)
else()
  add_library(gmmreg_gpu STATIC gmmreg/cuda/gauss_transform_cuda_stub.cc)
endif()

# The L-BFGS and L-BFGS-B optimizers, in C (third_party/lbfgs/README.md).
# Compiled as strict C11, without -ffast-math, as VXL compiles them.
add_library(gmmreg_lbfgs STATIC
    third_party/lbfgs/daxpy.c
    third_party/lbfgs/dcopy.c
    third_party/lbfgs/ddot.c
    third_party/lbfgs/dscal.c
    third_party/lbfgs/f2c_strings.c
    third_party/lbfgs/lbfgs.c
    third_party/lbfgs/lbfgsb.c
)
target_compile_definitions(gmmreg_lbfgs PRIVATE GMMREG_LBFGS_SRC)
set_target_properties(gmmreg_lbfgs PROPERTIES
    C_STANDARD 11 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(gmmreg_lbfgs PRIVATE -w)  # f2c output, kept as is
endif()
if(UNIX)
  target_link_libraries(gmmreg_lbfgs m)
endif()

# The registration library. Its name and its C entry point gmmreg_api() are
# part of the external interface.
add_library(gmmreg_api ${API_LIBRARY_TYPE}
    gmmreg/em_registration.cc
    gmmreg/gmmreg_api.cc
    gmmreg/grbf_cost_function.cc
    gmmreg/grbf_registration.cc
    gmmreg/optimizer.cc
    gmmreg/registration_base.cc
    gmmreg/registration_factory.cc
    gmmreg/rigid_cost_function.cc
    gmmreg/rigid_registration.cc
    gmmreg/tps_cost_function.cc
    gmmreg/tps_registration.cc
)
target_link_libraries(gmmreg_api
    gmmreg_utils gmmreg_grid_kernel gmmreg_gpu gmmreg_lbfgs vnl vcl)
if(UNIX)
  target_link_libraries(gmmreg_api m)
endif()

# Golden cases (data with known answers): shared by the accuracy tests and
# bench_golden. See golden/golden_cases.h.
add_library(golden_cases STATIC golden/golden_cases.cc)
target_link_libraries(golden_cases gmmreg_api vnl_algo vnl vcl)

# ---------------------------------------------------------------------------
# Programs. Their names are part of the external interface.
# ---------------------------------------------------------------------------

add_executable(gmmreg_demo apps/gmmreg_demo.cpp)
target_link_libraries(gmmreg_demo gmmreg_api)

add_executable(gmmreg_transform apps/gmmreg_transform.cpp)
target_link_libraries(gmmreg_transform gmmreg_utils vnl)
if(UNIX)
  target_link_libraries(gmmreg_transform m)
endif()

add_executable(gmmreg_aux apps/gmmreg_aux.cpp)
target_link_libraries(gmmreg_aux vnl vnl_algo)

add_executable(gmmreg_downsample apps/gmmreg_downsample.cpp)
target_link_libraries(gmmreg_downsample vnl)

add_executable(extract_correspondence apps/extract_correspondence.cpp)
target_link_libraries(extract_correspondence vnl)

add_executable(seq_rigid3d apps/seq_rigid3d.cpp)
target_link_libraries(seq_rigid3d gmmreg_api)

# Benchmarks.
add_executable(bench_gauss_transform bench/bench_gauss_transform.cpp)
target_link_libraries(bench_gauss_transform gmmreg_utils)

add_executable(test_gauss_transform bench/test_gauss_transform.cpp)
target_link_libraries(test_gauss_transform vnl)

add_executable(bench_golden bench/bench_golden.cpp)
target_link_libraries(bench_golden golden_cases)

# ---------------------------------------------------------------------------
# Tests (GoogleTest)
# ---------------------------------------------------------------------------

enable_testing()
find_package(Threads REQUIRED)
find_package(GTest REQUIRED)
include(GoogleTest)

# gmmreg_add_test(<name> <source> [LIBS <lib>...] [TESTDATA] [LOCK <name>])
#   TESTDATA runs the test in testdata/; LOCK serializes the tests that write
#   the same files there.
function(gmmreg_add_test name source)
  cmake_parse_arguments(ARG "TESTDATA" "LOCK" "LIBS" ${ARGN})
  add_executable(${name} ${source})
  target_link_libraries(${name} GTest::gtest_main Threads::Threads ${ARG_LIBS})
  set(discover_args)
  if(ARG_TESTDATA)
    list(APPEND discover_args
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata)
  endif()
  if(ARG_LOCK)
    list(APPEND discover_args PROPERTIES RESOURCE_LOCK ${ARG_LOCK})
  endif()
  gtest_discover_tests(${name} ${discover_args})
endfunction()

gmmreg_add_test(hello_gtest tests/hello_gtest.cc)

# Unit tests, next to the code they test.
gmmreg_add_test(config_test gmmreg/utils/config_test.cc LIBS gmmreg_utils)
gmmreg_add_test(downsample_utils_test gmmreg/utils/downsample_utils_test.cc)
gmmreg_add_test(eigen_types_test gmmreg/utils/eigen_types_test.cc LIBS vnl)
gmmreg_add_test(em_utils_test gmmreg/utils/em_utils_test.cc)
gmmreg_add_test(gauss_transform_test gmmreg/utils/gauss_transform_test.cc)
gmmreg_add_test(hash_grid_test gmmreg/utils/hash_grid_test.cc
                LIBS gmmreg_grid_kernel gmmreg_gpu)
gmmreg_add_test(io_utils_test gmmreg/utils/io_utils_test.cc LIBS vnl)
gmmreg_add_test(json_utils_test gmmreg/utils/json_utils_test.cc
                LIBS gmmreg_utils)
gmmreg_add_test(kdtree_gauss_transform_test
                gmmreg/utils/kdtree_gauss_transform_test.cc)
gmmreg_add_test(match_utils_test gmmreg/utils/match_utils_test.cc)
gmmreg_add_test(misc_utils_test gmmreg/utils/misc_utils_test.cc
                LIBS gmmreg_utils)
gmmreg_add_test(normalization_utils_test
                gmmreg/utils/normalization_utils_test.cc
                LIBS gmmreg_utils vnl)
gmmreg_add_test(rbf_utils_test gmmreg/utils/rbf_utils_test.cc
                LIBS vnl_algo vnl)
gmmreg_add_test(rotation_utils_test gmmreg/utils/rotation_utils_test.cc)
gmmreg_add_test(transform_utils_test gmmreg/utils/transform_utils_test.cc
                LIBS gmmreg_utils)
gmmreg_add_test(gauss_transform_cuda_test
                gmmreg/cuda/gauss_transform_cuda_test.cc LIBS gmmreg_gpu)
gmmreg_add_test(optimizer_test gmmreg/optimizer_test.cc
                LIBS gmmreg_api vnl_algo vnl)
gmmreg_add_test(rigid_cost_function_test gmmreg/rigid_cost_function_test.cc
                LIBS gmmreg_api)

# Registration tests on the fish data: they write into the same files in
# testdata/, so they don't run in parallel.
foreach(name config_format tps_l2 tps_kc grbf_l2 grbf_kc em_tps em_grbf)
  gmmreg_add_test(${name}_test tests/${name}_test.cc LIBS gmmreg_api
                  TESTDATA LOCK fish_full_testdata)
endforeach()
gmmreg_add_test(long_path_test tests/long_path_test.cc LIBS gmmreg_api
                TESTDATA)
gmmreg_add_test(multilevel_test tests/multilevel_test.cc LIBS gmmreg_api
                TESTDATA)
gmmreg_add_test(rigid_registration_test tests/rigid_registration_test.cc
                LIBS gmmreg_api TESTDATA)

# Accuracy tests on the golden cases.
foreach(name neuropal synthetic road dragon bunny lounge)
  gmmreg_add_test(${name}_test tests/${name}_test.cc
                  LIBS gmmreg_api golden_cases TESTDATA)
endforeach()
