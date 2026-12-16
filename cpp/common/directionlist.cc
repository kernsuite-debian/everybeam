// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "directionlist.h"

#include <measures/Measures/MEpoch.h>
#include <measures/Measures/MPosition.h>

#include "coords/itrfconverter.h"
#include "coords/itrfdirection.h"

namespace everybeam::common {
std::span<const vector3r_t> DirectionList::ToITRF(double time) const {
  if (!itrf_directions.empty()) {
    return itrf_directions;
  }

  // Return cached result when possible.
  std::lock_guard lock(mutex_);
  const auto iterator = itrf_cache.find(time);
  if (iterator != itrf_cache.end()) {
    return iterator->second;
  }

  // Lock is purposely kept locked, because otherwise a different thread may
  // query the cache and get an incomplete element.

  // Convert from J2000 to ITRF.
  coords::ItrfConverter itrf_converter(time);
  // This number is a bit arbitrary number, but this way:
  // - It should (typically) keep the cache under a megabyte or so.
  // - In an observations of 8 hours with 1 sec integration, all times will be
  // cached. In most cases, that's an upper limit on the number of time-elements
  // that are in one observation.
  constexpr size_t kMaxCacheSize = 30000;
  if (itrf_cache.size() > kMaxCacheSize) itrf_cache.clear();
  std::vector<vector3r_t>& result =
      itrf_cache.emplace(time, std::vector<vector3r_t>{}).first->second;
  result.reserve(j2000_directions.size());

  for (const std::pair<double, double>& dir : j2000_directions) {
    result.emplace_back(itrf_converter.RaDecToItrf(dir.first, dir.second));
  }

  return result;
}

std::span<const std::pair<double, double>> DirectionList::ToJ2000(
    double time) const {
  if (!j2000_directions.empty()) {
    return j2000_directions;
  }

  // Return cached result when possible.
  const auto it = j2000_cache.find(time);
  if (it != j2000_cache.end()) {
    return it->second;
  }

  casacore::MVPosition mv_position(coords::ITRFDirection::LOFARPosition()[0],
                                   coords::ITRFDirection::LOFARPosition()[1],
                                   coords::ITRFDirection::LOFARPosition()[2]);
  casacore::MPosition m_position(mv_position, casacore::MPosition::ITRF);
  casacore::MEpoch epoch(casacore::Quantity(time, "s"));

  casacore::MeasFrame frame(epoch, m_position);

  std::vector<std::pair<double, double>> result;
  result.reserve(itrf_directions.size());

  for (const vector3r_t& v : itrf_directions) {
    casacore::MVDirection dir_itrf(v[0], v[1], v[2]);

    // Convert to J2000
    casacore::MDirection::Convert to_j2000(
        casacore::MDirection::ITRF,
        casacore::MDirection::Ref(casacore::MDirection::J2000, frame));
    casacore::MDirection dir_j2000 = to_j2000(dir_itrf);

    const double ra = dir_j2000.getAngle("rad").getValue()[0];
    const double dec = dir_j2000.getAngle("rad").getValue()[1];

    result.emplace_back(ra, dec);
  }

  // Insert into cache and return.
  auto [insert_it, inserted] = j2000_cache.emplace(time, std::move(result));
  return insert_it->second;
}
}  // namespace everybeam::common
