// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_APPLYROTATION_H_
#define EVERYBEAM_APPLYROTATION_H_

#include "antenna.h"

#include <aocommon/matrix2x2.h>
#include <xtensor/containers/xadapt.hpp>

#include "../stationnode.h"
#include "responseparameters.h"
#include "../common/mathutils.h"
#include "../coords/itrfdirection.h"

namespace everybeam::response {

inline vector3r_t TransformToLocalDirection(
    const StationCoordinateSystem::Axes& coordinate_system_axes,
    const vector3r_t& direction) {
  return {
      dot(coordinate_system_axes.p, direction),
      dot(coordinate_system_axes.q, direction),
      dot(coordinate_system_axes.r, direction),
  };
}

/**
 * @brief Applies a coordinate-system rotation to a buffer of polarization
 * response matrices.
 *
 * This function rotates the polarization basis of each Jones matrix from the
 * global ITRF frame into the antenna's local coordinate system. The rotation
 * is computed per time–direction pair by evaluating the local east, north, and
 * direction vectors based on the station's antenna axes. Each resulting 2×2
 * rotation matrix is then applied to all frequencies for that time–direction
 * sample.
 *
 * @param buffer Should have a size of times x directions x frequencies to
 * receive and update the Jones matrices. Each entry is multiplied by the
 * rotation matrix defined by the local antenna coordinate system.
 *
 * @param antenna_axes The local coordinate axes of the antenna.
 *
 * @param response_parameters Contains the sampling of times, directions, and
 * frequencies, defining the layout of the buffer.
 */

inline void ApplyRotation(aocommon::MC2x2F* buffer,
                          const StationCoordinateSystem::Axes& antenna_axes,
                          const ResponseParameters& response_parameters) {
  const size_t n_times = response_parameters.times.size();
  const size_t n_directions = response_parameters.directions.Size();
  const size_t n_frequencies = response_parameters.frequencies.size();
  const size_t total_size = n_times * n_directions * n_frequencies;
  const std::array shape = {n_times, n_directions, n_frequencies};

  xt::xtensor_adaptor adaptor =
      xt::adapt(buffer, total_size, xt::no_ownership(), shape);

  const coords::ITRFDirection kNcp(vector3r_t{0.0, 0.0, 1.0});

  for (size_t t = 0; t < n_times; ++t) {
    const double time = response_parameters.times[t];
    const std::span<const vector3r_t> itrf_directions =
        response_parameters.directions.ToITRF(time);
    const vector3r_t ncp_t = kNcp.at(time);

    for (size_t d = 0; d < n_directions; ++d) {
      const vector3r_t& direction = itrf_directions[d];
      const vector3r_t east = normalize(cross(ncp_t, direction));
      const vector3r_t north = cross(direction, east);
      const vector3r_t l_east = TransformToLocalDirection(antenna_axes, east);
      const vector3r_t l_north = TransformToLocalDirection(antenna_axes, north);
      const vector3r_t l_direction =
          TransformToLocalDirection(antenna_axes, direction);
      const vector3r_t e_phi = normalize(cross(l_direction));
      const vector3r_t e_theta = cross(e_phi, l_direction);

      const float m00 = dot(e_theta, l_north);
      const float m01 = dot(e_theta, l_east);
      const float m10 = dot(e_phi, l_north);
      const float m11 = dot(e_phi, l_east);

      const aocommon::MC2x2F matrix(m00, m01, m10, m11);
      for (size_t f = 0; f < n_frequencies; ++f) {
        adaptor(t, d, f) *= matrix;
      }
    }
  }
}
}  // namespace everybeam::response
#endif  // EVERYBEAM_APPLYROTATION_H_
