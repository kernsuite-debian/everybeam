// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "../timecache.h"

#include <complex>
#include <cmath>
#include <iostream>

#include <boost/test/unit_test.hpp>
#include <boost/test/tools/floating_point_comparison.hpp>

#include "aocommon/matrix2x2.h"
#include "aocommon/matrix2x2diag.h"

#include "../beamformerlofarhba.h"
#include "../beammode.h"
#include "../common/types.h"
#include "../elementresponse.h"
#include "../load.h"
#include "../msreadutils.h"
#include "../options.h"
#include "../pointresponse/phasedarraypoint.h"
#include "../telescope/lofar.h"

#include "config.h"

using everybeam::BeamMode;
using everybeam::BeamNormalisationMode;
using everybeam::CreateTimeCache;
using everybeam::ElementResponseModel;
using everybeam::Load;
using everybeam::Options;
using everybeam::TimeCache;
using everybeam::vector3r_t;
using everybeam::pointresponse::PhasedArrayPoint;
using everybeam::pointresponse::PointResponse;
using everybeam::telescope::LOFAR;
using everybeam::telescope::Telescope;

/// This is a modified version of the HBAFixture from tlofar_hba.cc, using a
/// TimeCache object.
struct HbaCacheFixture {
  HbaCacheFixture() : time(4929192878.008341), frequency(138476562.5) {
    options.element_response_model = ElementResponseModel::kHamaker;
    ms = casacore::MeasurementSet{LOFAR_HBA_MOCK_MS};
    telescope = Load(ms, options);
    coord_system.width = 4;
    coord_system.height = 4;
    coord_system.ra = 2.15374123;
    coord_system.dec = 0.8415521;
    coord_system.dl = 0.5 * M_PI / 180.;
    coord_system.dm = 0.5 * M_PI / 180.;
    coord_system.l_shift = 0.0;
    coord_system.m_shift = 0.0;
    time_cache = std::make_unique<TimeCache>(CreateTimeCache(time, *telescope));
  }
  ~HbaCacheFixture(){};
  Options options;
  std::unique_ptr<Telescope> telescope;
  std::unique_ptr<TimeCache> time_cache;
  aocommon::CoordinateSystem coord_system;

  casacore::MeasurementSet ms;
  double time;
  double frequency;
};

BOOST_FIXTURE_TEST_SUITE(time_cache, HbaCacheFixture)

BOOST_AUTO_TEST_CASE(point_response_caching) {
  std::vector<std::complex<float>> point_buffer_1(4);
  constexpr BeamMode beam_mode = BeamMode::kFull;

  PointResponse& point_response = time_cache->GetPointResponse();

  point_response.Response(beam_mode, point_buffer_1.data(), coord_system.ra,
                          coord_system.dec, frequency, 23, 0);

  time_cache->UpdateTime(time + 100);
  point_response.Response(beam_mode, point_buffer_1.data(), coord_system.ra,
                          coord_system.dec, frequency, 23, 0);

  time_cache->SetUpdateInterval(100);

  time_cache->UpdateTime(time + 100);
  point_response.Response(beam_mode, point_buffer_1.data(), coord_system.ra,
                          coord_system.dec, frequency, 23, 0);

  time_cache->UpdateTime(time + 199);
  std::vector<std::complex<float>> point_buffer_2(4);
  point_response.Response(beam_mode, point_buffer_2.data(), coord_system.ra,
                          coord_system.dec, frequency, 23, 0);

  for (size_t i = 0; i != point_buffer_1.size(); ++i) {
    BOOST_CHECK_CLOSE(point_buffer_1[i], point_buffer_2[i], 1e-6);
  }

  time_cache->UpdateTime(time + 201);
  point_response.Response(beam_mode, point_buffer_2.data(), coord_system.ra,
                          coord_system.dec, frequency, 23, 0);

  for (size_t i = 0; i != point_buffer_1.size(); ++i) {
    BOOST_CHECK_PREDICATE(std::not_equal_to<std::complex<float>>(),
                          (point_buffer_1[i])(point_buffer_2[i]));
  }
}

BOOST_AUTO_TEST_CASE(point_response_caching_multi) {
  std::vector<double> frequencies({frequency, frequency});
  std::vector<aocommon::MC2x2F> point_buffer_1(2);
  const BeamMode beam_mode = BeamMode::kFull;

  PointResponse& point_response = time_cache->GetPointResponse();

  point_response.Response(beam_mode, point_buffer_1.data(), coord_system.ra,
                          coord_system.dec, frequencies, 23, 0);

  time_cache->UpdateTime(time + 100);
  point_response.Response(beam_mode, point_buffer_1.data(), coord_system.ra,
                          coord_system.dec, frequencies, 23, 0);

  time_cache->SetUpdateInterval(100);

  time_cache->UpdateTime(time + 100);
  point_response.Response(beam_mode, point_buffer_1.data(), coord_system.ra,
                          coord_system.dec, frequencies, 23, 0);

  time_cache->UpdateTime(time + 199);
  std::vector<aocommon::MC2x2F> point_buffer_2(2);
  point_response.Response(beam_mode, point_buffer_2.data(), coord_system.ra,
                          coord_system.dec, frequencies, 23, 0);

  for (size_t i = 0; i != point_buffer_1.size(); ++i) {
    for (size_t p = 0; p != 4; ++p)
      BOOST_CHECK_CLOSE(point_buffer_1[i].Get(p), point_buffer_2[i].Get(p),
                        1e-6);
  }

  time_cache->UpdateTime(time + 201);
  point_response.Response(beam_mode, point_buffer_2.data(), coord_system.ra,
                          coord_system.dec, frequencies, 23, 0);

  for (size_t i = 0; i != point_buffer_1.size(); ++i) {
    BOOST_CHECK_PREDICATE(std::not_equal_to<aocommon::MC2x2F>(),
                          (point_buffer_1[i])(point_buffer_2[i]));
  }
}

BOOST_AUTO_TEST_SUITE_END()
