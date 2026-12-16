set(PUBLIC_HEADER_DIR ${SCHAAPCOMMON_SOURCE_DIR}/include/schaapcommon/threading)

set(PUBLIC_HEADERS
    ${PUBLIC_HEADER_DIR}/dynamicfor.h ${PUBLIC_HEADER_DIR}/recursivefor.h
    ${PUBLIC_HEADER_DIR}/staticfor.h ${PUBLIC_HEADER_DIR}/threadpool.h)

if(DEFINED SKBUILD)
  # When building Python binary wheel using scikit-build, build a static
  # library. This approach avoids incompatiblities between binary wheels by
  # having each binary wheel include its own copy of schaapthreading.
  # Each binary wheel then has its own thread pool. Python applications that
  # for example use both Radler and EveryBeam should be aware of this behavior.
  set(SCHAAPTHREADING_LIBRARY_TYPE STATIC)
else()
  # For C++ application like DP3 and WSClean, build a shared library, so there
  # is a single thread pool for the entire application.
  set(SCHAAPTHREADING_LIBRARY_TYPE SHARED)
endif()

add_library(schaapthreading ${SCHAAPTHREADING_LIBRARY_TYPE} recursivefor.cc
                            threadpool.cc)
target_include_directories(schaapthreading
                           PRIVATE "$<BUILD_INTERFACE:${PUBLIC_HEADER_DIR}>")
target_link_options(schaapthreading PRIVATE -Wl,-z,notext)
# Putting the library in ${CMAKE_BINARY_DIR} simplifies locating it, especially
# when building schaapcommon as part of a larger project.
set_target_properties(schaapthreading PROPERTIES LIBRARY_OUTPUT_DIRECTORY
                                                 "${CMAKE_BINARY_DIR}")

# Install headers and add test directory when built as stand-alone.
if(SCHAAPCOMMON_MASTER_PROJECT)
  install(FILES ${PUBLIC_HEADERS} DESTINATION "include/schaapcommon/threading")
endif()

if(SCHAAPTHREADING_LIBRARY_TYPE STREQUAL "SHARED")
  # When schaapthreading is a shared library, make its symbols visible.
  set_target_properties(schaapthreading PROPERTIES CXX_VISIBILITY_PRESET
                                                   default)
  # Also, install it unconditionally, because the libraries using it need to
  # link to it at runtime.
  install(TARGETS schaapthreading DESTINATION lib)
endif()
