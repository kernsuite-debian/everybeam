// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "../common/directionlist.h"

#include <boost/test/unit_test.hpp>

BOOST_AUTO_TEST_SUITE(tdirectionlist)
const double kTime = 4.92183348e+09;
constexpr double kTolerance = 0.1;

// Helper: compare two 3D vectors
inline void CheckVectorEqual(const everybeam::vector3r_t& a,
                             const everybeam::vector3r_t& b,
                             double eps = kTolerance) {
  BOOST_CHECK_CLOSE(a[0], b[0], eps);
  BOOST_CHECK_CLOSE(a[1], b[1], eps);
  BOOST_CHECK_CLOSE(a[2], b[2], eps);
}

BOOST_AUTO_TEST_CASE(directions_j2000) {
  // Setup
  std::vector<std::pair<double, double>> j2000_vec{{1, 1}, {2, 2}, {3, 3}};
  everybeam::common::DirectionList j2000_dirs(j2000_vec);

  // Check if passed directions are stored correctly.
  for (size_t i = 0; i < j2000_vec.size(); ++i) {
    BOOST_CHECK_EQUAL(j2000_vec[i].first, j2000_dirs.ToJ2000(0.0)[i].first);
    BOOST_CHECK_EQUAL(j2000_vec[i].second, j2000_dirs.ToJ2000(0.0)[i].second);
  }
  // Check conversion.
  BOOST_CHECK_EQUAL(j2000_dirs.ToITRF(kTime).size(), 3);
}

BOOST_AUTO_TEST_CASE(directions_itrf) {
  // Setup
  std::vector<everybeam::vector3r_t> itrf_vec{{1, 1, 1}, {2, 2, 2}, {3, 3, 3}};
  everybeam::common::DirectionList itrf_dirs(itrf_vec);

  // Check if passed directions are stored correctly.
  for (size_t i = 0; i < itrf_vec.size(); ++i) {
    BOOST_CHECK_EQUAL(itrf_vec[i][0], itrf_dirs.ToITRF(0.0)[i][0]);
    BOOST_CHECK_EQUAL(itrf_vec[i][1], itrf_dirs.ToITRF(0.0)[i][1]);
    BOOST_CHECK_EQUAL(itrf_vec[i][2], itrf_dirs.ToITRF(0.0)[i][2]);
  }
  // Check conversion.
  BOOST_CHECK_EQUAL(itrf_dirs.ToJ2000(kTime).size(), 3);
}

BOOST_AUTO_TEST_CASE(conversion_roundtrip) {
  // Random, asymmetric test directions
  std::vector<everybeam::vector3r_t> itrf_vec{{0.2673, 0.5345, 0.8018},
                                              {-0.3210, 0.1234, 0.9387},
                                              {0.0001, -0.9999, 0.0100}};
  everybeam::common::DirectionList dirs(itrf_vec);

  // Convert ITRF -> J2000 -> ITRF
  std::span<const std::pair<double, double>> to_j2000 = dirs.ToJ2000(kTime);
  everybeam::common::DirectionList j2000_dirs(to_j2000);
  std::span<const everybeam::vector3r_t> back_to_itrf =
      j2000_dirs.ToITRF(kTime);

  for (size_t i = 0; i < itrf_vec.size(); ++i)
    CheckVectorEqual(itrf_vec[i], back_to_itrf[i], kTolerance);
}

BOOST_AUTO_TEST_SUITE_END()
