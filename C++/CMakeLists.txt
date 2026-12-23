CMAKE_MINIMUM_REQUIRED(VERSION 3.10...3.28)
cmake_policy(SET CMP0003 NEW)
cmake_policy(SET CMP0012 NEW)

PROJECT(GMMREG)
SET(CMAKE_CXX_STANDARD 17)
SET(CMAKE_POSITION_INDEPENDENT_CODE ON)

# Set a default build type if none was specified
set(default_build_type "Release")
if(NOT CMAKE_BUILD_TYPE AND NOT WIN32)
  message(STATUS "Setting build type to '${default_build_type}' as none was specified.")
  set(CMAKE_BUILD_TYPE "${default_build_type}" CACHE
      STRING "Choose the type of build." FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release"
    "MinSizeRel" "RelWithDebInfo")
endif()

# -ffast-math lets the compiler reorder floating-point sums, which is what the
# vectorized loops need: without it registration is 1.4-1.8x slower.
# -fno-finite-math-only keeps infinities and NaNs meaningful, so std::isfinite
# and NaN checks work; it costs no measurable time.
SET(GCC_FASTMATH_FLAGS "-ffast-math -fno-finite-math-only -msse4.2")
SET(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} ${GCC_FASTMATH_FLAGS}")

# The CMake command FIND_PACKAGE(VXL) attempts to find VXL binary
# installation.  CMake will look in the directory specified by the
# CMake variable VXL_DIR.  Normally, CMake will initially not find
# VXL, will warn you that it could not find VXL, and then give you the
# chance to set the variable VXL_DIR and reconfigure.  VXL_DIR now
# replaces VXL_BINARY_PATH.

FIND_PACKAGE(VXL)

# Whether FIND_PACKAGE(VXL) worked is stored in the variable
# VXL_FOUND.  If VXL was found we then include `UseVXL.cmake'
# which will set many variables prefixed with VXL_ that your project
# can use to determine what parts of VXL are present and how to use
# them.  `UseVXL.cmake' holds all the necessary definitions that
# CMake needs to use VXL.

IF(VXL_FOUND)
  INCLUDE(${VXL_CMAKE_DIR}/UseVXL.cmake)
ENDIF(VXL_FOUND)

# `UseVXL.cmake' will in turn include the file
# `VXLConfig.cmake' from the top of the VXL build tree.  You
# should look at this file to see what CMake variables are imported.

# To set VXL_DIR, you could rely on an environment variable:
# SET( VXL_DIR $ENV{VXLBIN} )
# However, you must then make sure that VXLBIN is set correctly every
# time that cmake is run.  This is often a source of much frustration
# and is not recommended.
#
# Another option is to set the path directly:
#   SET( VXL_DIR/usr/local/vxl-1.0-beta2/bin )
# This has the drawback that the CMakeLists.txt file (this file) has
# to be modified to suit your particular setup, which may cause
# trouble.  If this file is under CVS control, for example, you may
# inadvertently commit it with your local setup hard-coded, thus
# playing havoc with other users.

# The rest of this CMakeLists.txt file could contain commands as seen
# in the previous examples, or might just be SUBDIRS commands.


# Remember that all CMake variables defining the VXL configuration
# begin with "VXL_".  If you want to use VGUI in a client project you
# should use something like this.

#OPTION(BUILD_PYTHON_EXT "Build the Python extension." OFF)
#OPTION(BUILD_MATLAB_MEX "Build the Matlab MEX file." OFF)
OPTION(BUILD_API_SHARED "Build the gmmreg_api libraries shared." OFF)

#OPTION(BUILD_RIGID3D_SHARED "Build the gmmreg_rigid3d libraries shared." OFF)


IF(BUILD_API_SHARED)
  SET(API_LIBRARY_TYPE SHARED)
ELSE(BUILD_API_SHARED)
  SET(API_LIBRARY_TYPE STATIC)
ENDIF(BUILD_API_SHARED)


IF(WIN32)
  ADD_DEFINITIONS(-DWIN32 -D_CRT_SECURE_NO_DEPRECATE -D_CRT_NONSTDC_NO_DEPRECATE)
ENDIF(WIN32)

find_package(OpenMP)
if (OPENMP_FOUND)
    set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()

SET(GMMREG_API_SRCS
    gmmreg_api.cpp
    gmmreg_factory.cpp
    gmmreg_base.cpp
    gmmreg_cpd.cpp
    gmmreg_grbf.cpp
    gmmreg_grbf_func.cpp
    gmmreg_rigid.cpp
    gmmreg_rigid_func.cpp
    gmmreg_tps.cpp
    gmmreg_tps_func.cpp
    utils/misc_utils.cc
    utils/json_utils.cc
    utils/transform_utils.cc
    utils/config.cc
)
file(GLOB_RECURSE GMMREG_API_HDRS *.h)

#IF( VXL_VNL_FOUND )
INCLUDE_DIRECTORIES( ${VXL_VNL_INCLUDE_DIR} )

SET(gauss_transform_sources ${gauss_transform_sources}
    test_gauss_transform.cpp
)
ADD_EXECUTABLE(test_gauss_transform ${gauss_transform_sources}
)
TARGET_LINK_LIBRARIES(test_gauss_transform vnl_algo vnl vcl)

ADD_EXECUTABLE(bench_gauss_transform bench_gauss_transform.cpp)
TARGET_LINK_LIBRARIES(bench_gauss_transform vnl_algo vnl vcl)

ADD_EXECUTABLE(gmmreg_aux gmmreg_aux.cpp
)
TARGET_LINK_LIBRARIES(gmmreg_aux vnl vnl_algo)

ADD_EXECUTABLE(extract_correspondence
    extract_correspondence.cpp
)
TARGET_LINK_LIBRARIES(extract_correspondence vnl vnl_algo)

# HashGrid's vectorized inner loop (utils/grid_kernel.h). Only this file is
# built for AVX2 and FMA; the rest stays SSE4.2, and the kernel is used only
# on CPUs that have both. On other compilers or processors the file is
# empty and HashGrid keeps its scalar loop.
add_library(gmmreg_grid_kernel STATIC utils/grid_kernel_avx2.cc)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$" AND
   CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(gmmreg_grid_kernel PRIVATE -mavx2 -mfma)
  target_compile_definitions(gmmreg_grid_kernel PUBLIC GMMREG_HAVE_AVX2_KERNEL)
endif()
set_target_properties(gmmreg_grid_kernel PROPERTIES POSITION_INDEPENDENT_CODE ON)

# Optional GPU path for the Gauss transforms (the `gpu` config key; see
# cuda/gauss_transform_cuda.h). Off by default: then the stub is built, and
# `gpu = 1` falls back to the CPU. Needs the CUDA toolkit, e.g. the image
# from Dockerfile.builder-cuda. CMAKE_CUDA_ARCHITECTURES defaults to 75
# (Turing, e.g. RTX 2080 Ti); pass your GPU's, or "native".
option(GMMREG_USE_CUDA "Build the CUDA path for the Gauss transforms" OFF)
if(GMMREG_USE_CUDA)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES 75)
  endif()
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  add_library(gmmreg_gpu STATIC cuda/gauss_transform_cuda.cu)
  target_link_libraries(gmmreg_gpu PUBLIC CUDA::cudart_static)
  target_compile_definitions(gmmreg_gpu PUBLIC GMMREG_HAVE_CUDA)
else()
  add_library(gmmreg_gpu STATIC cuda/gauss_transform_cuda_stub.cc)
endif()
set_target_properties(gmmreg_gpu PROPERTIES POSITION_INDEPENDENT_CODE ON)

ADD_LIBRARY(gmmreg_api ${API_LIBRARY_TYPE} ${GMMREG_API_SRCS} ${GMMREG_API_HDRS})
TARGET_LINK_LIBRARIES(gmmreg_api gmmreg_grid_kernel gmmreg_gpu vnl_algo vnl vcl)

# Golden cases (data with known answers): shared by the accuracy tests and
# bench_golden. See golden/golden_cases.h.
add_library(golden_cases STATIC golden/golden_cases.cc)
target_include_directories(golden_cases PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(golden_cases gmmreg_api vnl_algo vnl vcl)
add_executable(bench_golden golden/bench_golden.cpp)
target_link_libraries(bench_golden golden_cases)
IF(UNIX)
  TARGET_LINK_LIBRARIES(gmmreg_api m)
ENDIF(UNIX)


SET(gmmreg_demo_sources ${gmmreg_demo_sources}
  gmmreg_demo.cpp
)

ADD_EXECUTABLE(gmmreg_demo ${gmmreg_demo_sources}
)
TARGET_LINK_LIBRARIES(gmmreg_demo gmmreg_api)

SET(gmmreg_transform_sources ${gmmreg_transform_sources}
  gmmreg_transform.cpp
)

ADD_EXECUTABLE(gmmreg_transform ${gmmreg_transform_sources}
  utils/config.cc
)
TARGET_LINK_LIBRARIES(gmmreg_transform vnl vnl_algo vcl)
IF(UNIX)
  TARGET_LINK_LIBRARIES(gmmreg_transform m)
ENDIF(UNIX)

ADD_EXECUTABLE(gmmreg_downsample gmmreg_downsample.cpp)
TARGET_LINK_LIBRARIES(gmmreg_downsample vnl)

ADD_EXECUTABLE(seq_rigid3d seq_rigid3d.cpp)
TARGET_INCLUDE_DIRECTORIES(seq_rigid3d PRIVATE ${VXL_VNL_INCLUDE_DIR})
TARGET_LINK_LIBRARIES(seq_rigid3d gmmreg_api)

#ENDIF( VXL_VNL_FOUND )

# Unit tests using GoogleTest
enable_testing()
find_package(Threads REQUIRED)
find_package(GTest REQUIRED)
include(GoogleTest)

add_executable(hello_gtest tests/hello_gtest.cc)
target_link_libraries(hello_gtest GTest::gtest_main)
gtest_discover_tests(hello_gtest)

add_subdirectory(utils)

# TOML and INI configs must give identical registration results.
add_executable(config_format_test tests/config_format_test.cc)
target_include_directories(config_format_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(config_format_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(config_format_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
    PROPERTIES RESOURCE_LOCK fish_full_testdata
)

add_executable(tps_l2_test tests/tps_l2_test.cc)
target_include_directories(tps_l2_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(tps_l2_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(tps_l2_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
    PROPERTIES RESOURCE_LOCK fish_full_testdata
)

add_executable(tps_kc_test tests/tps_kc_test.cc)
target_include_directories(tps_kc_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(tps_kc_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(tps_kc_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
    PROPERTIES RESOURCE_LOCK fish_full_testdata
)

add_executable(grbf_l2_test tests/grbf_l2_test.cc)
target_include_directories(grbf_l2_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(grbf_l2_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(grbf_l2_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
    PROPERTIES RESOURCE_LOCK fish_full_testdata
)

add_executable(grbf_kc_test tests/grbf_kc_test.cc)
target_include_directories(grbf_kc_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(grbf_kc_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(grbf_kc_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
    PROPERTIES RESOURCE_LOCK fish_full_testdata
)

add_executable(em_tps_test tests/em_tps_test.cc)
target_include_directories(em_tps_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(em_tps_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(em_tps_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
    PROPERTIES RESOURCE_LOCK fish_full_testdata
)

add_executable(em_grbf_test tests/em_grbf_test.cc)
target_include_directories(em_grbf_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(em_grbf_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(em_grbf_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
    PROPERTIES RESOURCE_LOCK fish_full_testdata
)

add_executable(long_path_test tests/long_path_test.cc)
target_include_directories(long_path_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(long_path_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(long_path_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
)

add_executable(neuropal_test tests/neuropal_test.cc)
target_include_directories(neuropal_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(neuropal_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
    golden_cases
)
gtest_discover_tests(neuropal_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
)

add_executable(gauss_transform_cuda_test cuda/gauss_transform_cuda_test.cc)
target_include_directories(gauss_transform_cuda_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(gauss_transform_cuda_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_gpu
    vnl
)
gtest_discover_tests(gauss_transform_cuda_test)

add_executable(synthetic_test tests/synthetic_test.cc)
target_include_directories(synthetic_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(synthetic_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
    golden_cases
)
gtest_discover_tests(synthetic_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
)

add_executable(road_test tests/road_test.cc)
target_include_directories(road_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(road_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
    golden_cases
)
gtest_discover_tests(road_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
)

add_executable(dragon_test tests/dragon_test.cc)
target_include_directories(dragon_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(dragon_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
    golden_cases
)
gtest_discover_tests(dragon_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
)

add_executable(gmmreg_rigid_func_test tests/gmmreg_rigid_func_test.cc)
target_include_directories(gmmreg_rigid_func_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(gmmreg_rigid_func_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(gmmreg_rigid_func_test)

add_executable(rigid_registration_test tests/rigid_registration_test.cc)
target_include_directories(rigid_registration_test PRIVATE ${VXL_VNL_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(rigid_registration_test
    GTest::gtest_main
    Threads::Threads
    gmmreg_api
)
gtest_discover_tests(rigid_registration_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/testdata
)
