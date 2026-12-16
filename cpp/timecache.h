// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_TIMECACHE_H_
#define EVERYBEAM_TIMECACHE_H_

#include <memory>

#include "telescope/telescope.h"
#include "telescope.h"
#include "common/types.h"
#include "pointresponse/pointresponse.h"

namespace everybeam {

class EVERYBEAM_PUBLIC_API TimeCache {
 public:
  pointresponse::PointResponse& GetPointResponse() const {
    return *point_response_;
  }

  double Time() const { return time_; }

  /**
   * @brief Change the time of this time cache. Returns true if the cached
   * time_ is changed.
   *
   * @param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   */
  bool UpdateTime(double time) {
    // Second condition enables "backwards marching" in time
    if (time - time_ > update_interval_ || time_ - time > 0.0) {
      time_ = time;
      point_response_->UpdateTime(GetIntervalMidPoint());

      return true;
    }

    return false;
  }

  /**
   * @brief Set interval for updating the time. Can be used for caching
   * ITRF direction vectors.
   *
   * @param update_interval Update interval (s)
   */
  void SetUpdateInterval(double update_interval) {
    update_interval_ = update_interval;
  }

  double GetIntervalMidPoint() const { return time_ + 0.5 * update_interval_; }

 private:
  friend TimeCache CreateTimeCache(double time, const Telescope& telescope);
  friend TimeCache CreateTimeCache(double time,
                                   const telescope::Telescope& telescope);

  explicit TimeCache(
      double time, std::unique_ptr<pointresponse::PointResponse> point_response)
      : point_response_(std::move(point_response)), time_(time) {}

  explicit TimeCache(double time) : time_(time) {}

  std::unique_ptr<pointresponse::PointResponse> point_response_;
  double time_ = 0.0;
  double update_interval_ = 0.0;
};

/**
 * @brief Creates a time cache object used to specify the times at which to
 * calculate the response.
 *
 * @param time The time for which to calculate the response.
 * @param telescope A everybeam::Telescope object returned by the load function.
 */
EVERYBEAM_PUBLIC_API inline TimeCache CreateTimeCache(
    double time, const Telescope& telescope) {
  if (!telescope.GetOldTelescope()) {
    return TimeCache(time);
  }

  return TimeCache(time, telescope.GetOldTelescope()->GetPointResponse(time));
}

/**
 * @brief Creates a time cache object used to specify the times at which to
 * calculate the response.
 *
 * @param time The time for which to calculate the response.
 * @param telescope A everybeam::telescope::Telescope object returned by the
 * load function.
 */
EVERYBEAM_PUBLIC_API inline TimeCache CreateTimeCache(
    double time, const telescope::Telescope& telescope) {
  return TimeCache(time, telescope.GetPointResponse(time));
}

}  // namespace everybeam

#endif  // EVERYBEAM_TIMECACHE_H_
