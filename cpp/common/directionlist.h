// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_CPP_COMMON_DIRECTION_LIST_H_
#define EVERYBEAM_CPP_COMMON_DIRECTION_LIST_H_

#include <mutex>
#include <span>
#include <vector>
#include <unordered_map>

#include "types.h"

namespace everybeam::common {

/**
 * @class DirectionList
 * @brief Represents directional vectors in either ITRF or J2000 coordinate
 * systems, and allows conversion between them.
 *
 * This class stores directional information in either ITRF (International
 * Terrestrial Reference Frame) or J2000 (celestial) coordinates, and provides
 * functionality to convert between the two systems.
 */
class DirectionList {
 public:
  DirectionList() = default;

  explicit DirectionList(std::span<const vector3r_t> directions) {
    itrf_directions.assign(directions.begin(), directions.end());
  }

  explicit DirectionList(
      std::span<const std::pair<double, double>> directions) {
    j2000_directions.assign(directions.begin(), directions.end());
  }

  size_t Size() const {
    return std::max(itrf_directions.size(), j2000_directions.size());
  }

  /**
   * @brief Converts stored J2000 directions to ITRF directions for the given
   * time.
   * @param time Time, modified Julian date, in seconds.
   * @return A span of converted ITRF directions.
   */
  std::span<const vector3r_t> ToITRF(double time) const;

  /**
   * @brief Converts stored ITRF directions to J2000 directions for the given
   * time.
   * @param time Time, modified Julian date, in seconds.
   * @return A span of converted ITRF directions.
   */
  std::span<const std::pair<double, double>> ToJ2000(double time) const;

 private:
  std::vector<vector3r_t> itrf_directions;
  std::vector<std::pair<double, double>> j2000_directions;
  /**
   * This Mutex protects the cache. It was introduced because it was not
   * entirely sure whether DirectionList can be called from multiple threads,
   * but it seems possible: DP3 DDECal parallelizes over predicted directions,
   * and each direction calls everybeam without synchronisation.
   */
  mutable std::mutex mutex_;
  mutable std::unordered_map<double, std::vector<vector3r_t>> itrf_cache;
  mutable std::unordered_map<double, std::vector<std::pair<double, double>>>
      j2000_cache;
};
}  // namespace everybeam::common

#endif  // EVERYBEAM_CPP_COMMON_DIRECTIONS_H_
