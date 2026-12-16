// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_RESPONSEPARAMETERS_H_
#define EVERYBEAM_RESPONSEPARAMETERS_H_

#include "../beammode.h"

#include <span>

#include "../common/types.h"
#include "../common/directionlist.h"

namespace everybeam::response {
struct ResponseParameters {
  std::span<const double> times;
  common::DirectionList directions;
  std::span<const double> frequencies;
  size_t field_id;
  BeamMode beam_mode;
  ResponseParameters(BeamMode beam_mode, std::span<const double> times,
                     std::span<const std::pair<double, double>> directions,
                     std::span<const double> frequencies, size_t field_id)
      : times(times),
        directions(directions),
        frequencies(frequencies),
        field_id(field_id),
        beam_mode(beam_mode) {}

  ResponseParameters(BeamMode beam_mode, std::span<const double> times,
                     std::span<const vector3r_t> directions,
                     std::span<const double> frequencies, size_t field_id)
      : times(times),
        directions(directions),
        frequencies(frequencies),
        field_id(field_id),
        beam_mode(beam_mode) {}

  /// Number of elements in the result of the response function for a single
  /// station.
  size_t GetTotalSize() const {
    return times.size() * directions.Size() * frequencies.size();
  }
};
}  // namespace everybeam::response

#endif  // EVERYBEAM_RESPONSEPARAMETERS_H_
