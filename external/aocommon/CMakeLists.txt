# 'FetchContent' in FetchXTensor.cmake requires CMake 3.11.
# 'add_compile_definitions' in FetchXTensor.cmake requires CMake 3.12.
cmake_minimum_required(VERSION 3.12)

project(aocommon LANGUAGES CXX)

# Check if this project is the master project or if it is used as
# subproject in another project
if(${CMAKE_CURRENT_SOURCE_DIR} STREQUAL ${CMAKE_SOURCE_DIR})
  set(AOCOMMON_MASTER_PROJECT TRUE)
else()
  set(AOCOMMON_MASTER_PROJECT FALSE)
endif()

option(BUILD_TESTS "Enables building and running of the tests"
       ${AOCOMMON_MASTER_PROJECT})

set(AOCOMMON_ROOT_DIR
    ${CMAKE_CURRENT_SOURCE_DIR}
    CACHE INTERNAL "Root directory of aocommon")
set(AOCOMMON_INCLUDE_DIR
    ${AOCOMMON_ROOT_DIR}/include
    CACHE INTERNAL "Include directory of aocommon")
set(AOCOMMON_CMAKE_DIR
    ${AOCOMMON_ROOT_DIR}/CMake
    CACHE INTERNAL "aocommon directory that contains its cmake files")

if(BUILD_TESTS)
  set(CMAKE_CXX_STANDARD 20)
  set(CMAKE_CXX_STANDARD_REQUIRED YES)
  set(CMAKE_CXX_EXTENSIONS OFF)

  add_compile_options(
    # Use -O3 for building the tests, since projects using aocommon typically
    # build with -O3, too.
    # A drawback of -O3 is that the coverage report is less accurate: Since the
    # compiler optimizes out code like StaticFor::CallFunction, gcovr incorrectly
    # says it is not covered.
    -O3
    -Wall
    -Wnon-virtual-dtor
    -Wzero-as-null-pointer-constant
    -Wduplicated-branches
    -Wundef
    -Wvla
    -Wpointer-arith
    -Wextra
    -Wno-unused-parameter
    -ggdb)

  # User may optionally set `TARGET_CPU` if `PORTABLE=OFF`
  option(PORTABLE
         "Build portable binaries (with slightly decreased performance)" OFF)
  include(CMake/SetTargetCPU.cmake)

  # add target to generate API documentation with Doxygen
  find_package(Threads REQUIRED)
  find_package(Doxygen)

  if(DOXYGEN_FOUND)
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile.in
                   ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile @ONLY)
    add_custom_target(
      doc
      ${DOXYGEN_EXECUTABLE} ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
      COMMENT "Generating API documentation with Doxygen"
      VERBATIM)
  endif(DOXYGEN_FOUND)

  find_package(Boost REQUIRED COMPONENTS unit_test_framework)

  include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include)

  # Casacore has a separate CMake file in this directory
  set(CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/CMake)
  set(CASACORE_MAKE_REQUIRED_EXTERNALS_OPTIONAL TRUE)
  find_package(Casacore REQUIRED COMPONENTS casa ms tables measures)
  include_directories(SYSTEM ${CASACORE_INCLUDE_DIRS})

  find_package(CFITSIO REQUIRED)
  include_directories(SYSTEM ${CFITSIO_INCLUDE_DIR})

  include(CMake/FetchXTensor.cmake)

  add_executable(
    runtests
    tests/runtests.cpp
    tests/tangle.cpp
    tests/tbanddata.cpp
    tests/tcloned_ptr.cpp
    tests/tfits.cpp
    tests/tfluxdensity.cpp
    tests/thmatrix4x4.cpp
    tests/timage.cpp
    tests/timagecoordinates.cpp
    tests/tjaggedarray.cpp
    tests/tlane.cpp
    tests/tlogfilter.cpp
    tests/tlogger.cpp
    tests/tmatrix2x2.cpp
    tests/tmatrix2x2diag.cpp
    tests/tmatrix4x4.cpp
    tests/tmultiarray.cpp
    tests/tmultibanddata.cpp
    tests/toptionalnumber.cpp
    tests/toverlappingtaskprocessor.cpp
    tests/tpolarization.cpp
    tests/tprogressbar.cpp
    tests/tpyuniqueptr.cpp
    tests/tqueue.cpp
    tests/tradeccoord.cpp
    tests/tscopeexit.cpp
    tests/tserialstream.cpp
    tests/tspan.cpp
    tests/ttaskqueue.cpp
    tests/tthrowruntimeerror.cpp
    tests/ttransform_if.cpp
    tests/tutensor.cpp
    tests/tuvector.cpp
    tests/tvectormap.cpp
    tests/tvectorset.cpp
    tests/avx/tDiagonalMatrixComplexDouble2x2.cpp
    tests/avx/tDiagonalMatrixComplexFloat2x2.cpp
    tests/avx/tMatrixComplexDouble2x2.cpp
    tests/avx/tMatrixComplexFloat2x2.cpp)
  target_link_libraries(runtests ${Boost_LIBRARIES} ${CMAKE_THREAD_LIBS_INIT}
                        ${CASACORE_LIBRARIES} ${CFITSIO_LIBRARY} xtensor)

  add_custom_target(execute_runtests_target ALL DEPENDS execute_runtests)
  add_custom_command(
    OUTPUT execute_runtests
    COMMAND runtests
    DEPENDS runtests)

  add_custom_target(
    coverage
    COMMAND
      gcovr --merge-lines -r ${CMAKE_SOURCE_DIR} -e '.*/tests/.*' -e
      '.*/CompilerIdCXX/.*' -e '_deps/.*' --txt --xml coverage.xml
      ${CMAKE_BINARY_DIR}
    DEPENDS execute_runtests)

  # CMAKE_CXX_FLAGS does not contain all flags.
  # For example, CMake derives C++ version flags from CMAKE_CXX_STANDARD etc.
  message(STATUS "Flags passed to C++ compiler (incomplete): "
                 ${CMAKE_CXX_FLAGS})
endif(BUILD_TESTS)
