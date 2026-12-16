# Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

find_package(GSL REQUIRED)
target_link_libraries(${SCHAAPCOMMON_PROJECT_NAME} GSL::gsl)

get_filename_component(MODULE ${CMAKE_CURRENT_SOURCE_DIR} NAME)

set(PUBLIC_HEADER_DIR ${SCHAAPCOMMON_SOURCE_DIR}/include/schaapcommon/${MODULE})

set(PUBLIC_HEADERS
    ${PUBLIC_HEADER_DIR}/gaussianfitter.h
    ${PUBLIC_HEADER_DIR}/nlplfitter.h
    ${PUBLIC_HEADER_DIR}/polynomialchannelfitter.h
    ${PUBLIC_HEADER_DIR}/polynomialfitter.h
    ${PUBLIC_HEADER_DIR}/spectralfitter.h)

target_sources(
  ${SCHAAPCOMMON_PROJECT_NAME}
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/gaussianfitter.cc
          ${CMAKE_CURRENT_SOURCE_DIR}/nlplfitter.cc
          ${CMAKE_CURRENT_SOURCE_DIR}/polynomialchannelfitter.cc
          ${CMAKE_CURRENT_SOURCE_DIR}/polynomialfitter.cc
          ${CMAKE_CURRENT_SOURCE_DIR}/spectralfitter.cc)

# Simplifies including the public headers.
target_include_directories(${SCHAAPCOMMON_PROJECT_NAME}
                           PRIVATE "$<BUILD_INTERFACE:${PUBLIC_HEADER_DIR}>")

# Install headers and add test directory when built as stand-alone.
if(SCHAAPCOMMON_MASTER_PROJECT)
  install(FILES ${PUBLIC_HEADERS}
          DESTINATION "include/${CMAKE_PROJECT_NAME}/${MODULE}")
endif()
