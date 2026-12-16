// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "dipoleelementmodel.h"

#include <xtensor/containers/xadapt.hpp>

#include "beamformer.h"
#include "common/mathutils.h"
#include "response/applyrotation.h"
#include "response/responseparameters.h"

namespace everybeam::elementmodel {

namespace {
constexpr StationCoordinateSystem::Axes kLofarAntennaOrientation = {
    {
        -M_SQRT1_2,
        -M_SQRT1_2,
        0.0,
    },
    {
        M_SQRT1_2,
        -M_SQRT1_2,
        0.0,
    },
    {0.0, 0.0, 1.0},
};

StationCoordinateSystem::Axes TransformAxes(
    const StationCoordinateSystem::Axes& basis_axes,
    const StationCoordinateSystem::Axes& axes_to_transform) {
  StationCoordinateSystem::Axes transformed_axes;
  transformed_axes.p = axes_to_transform.p[0] * basis_axes.p +
                       axes_to_transform.p[1] * basis_axes.q +
                       axes_to_transform.p[2] * basis_axes.r;

  transformed_axes.q = axes_to_transform.q[0] * basis_axes.p +
                       axes_to_transform.q[1] * basis_axes.q +
                       axes_to_transform.q[2] * basis_axes.r;

  transformed_axes.r = axes_to_transform.r[0] * basis_axes.p +
                       axes_to_transform.r[1] * basis_axes.q +
                       axes_to_transform.r[2] * basis_axes.r;
  return transformed_axes;
}

/**
 * @brief Returns a vector of transformed ITRF positions (from local to the
 * antenna field to global) based on the given coordinate system.
 */
std::vector<vector3r_t> ToGlobal(
    const StationCoordinateSystem& coordinate_system,
    const std::vector<vector3r_t>& local_vectors) {
  std::vector<vector3r_t> global_vectors;
  global_vectors.reserve(local_vectors.size());

  const vector3r_t& p = coordinate_system.axes.p;
  const vector3r_t& q = coordinate_system.axes.q;
  const vector3r_t& r = coordinate_system.axes.r;

  for (const vector3r_t& v : local_vectors) {
    global_vectors.push_back({v[0] * p[0] + v[1] * q[0] + v[2] * r[0],
                              v[0] * p[1] + v[1] * q[1] + v[2] * r[1],
                              v[0] * p[2] + v[1] * q[2] + v[2] * r[2]});
  }

  return global_vectors;
}

/**
 * @brief Returns the difference between the incoming direction and the pointing
 * direction. Taking into account cases where the subband frequency does not
 * equal the observation frequency.
 */
std::vector<vector3r_t> GetDeltaDirections(
    const common::DirectionList& field_directions,
    std::span<const double> reference_frequencies,
    const response::ResponseParameters& response_parameters) {
  std::vector<vector3r_t> delta_directions;
  delta_directions.reserve(response_parameters.GetTotalSize());

  assert(reference_frequencies.size() ==
         response_parameters.frequencies.size());

  for (double time : response_parameters.times) {
    for (const vector3r_t& direction :
         response_parameters.directions.ToITRF(time)) {
      for (size_t i = 0; i < response_parameters.frequencies.size(); ++i) {
        const vector3r_t& pointing_direction_itrf =
            field_directions.ToITRF(time)[response_parameters.field_id];

        // Weighted subtraction of the directions, with weights given by
        // corresponding freqs. Purpose is to correctly handle the case where
        // subband_frequency != frequency.
        delta_directions.emplace_back(
            reference_frequencies[i] * pointing_direction_itrf -
            response_parameters.frequencies[i] * direction);
      }
    }
  }
  return delta_directions;
}

}  // namespace

void DipoleElementModel::ElementResponses(
    aocommon::MC2x2F* buffer, const StationNode& station_node,
    const response::ResponseParameters& response_parameters,
    [[maybe_unused]] const common::DirectionList& field_directions) const {
  const size_t n_times = response_parameters.times.size();
  const size_t n_directions = response_parameters.directions.Size();
  const size_t n_frequencies = response_parameters.frequencies.size();
  const size_t total_size = n_times * n_directions * n_frequencies;
  const std::array shape = {n_times, n_directions, n_frequencies};

  xt::xtensor_adaptor adaptor =
      xt::adapt(buffer, total_size, xt::no_ownership(), shape);

  for (size_t time_index = 0; time_index < n_times; ++time_index) {
    std::span<const vector3r_t> directions_itrf =
        response_parameters.directions.ToITRF(
            response_parameters.times[time_index]);

    for (size_t dir_index = 0; dir_index < n_directions; ++dir_index) {
      const vector3r_t& direction_itrf = directions_itrf[dir_index];
      // Project the ITRF direction into the local station frame.
      const double x_local =
          dot(direction_itrf, station_node.GetCoordinateSystem().axes.p);
      const double y_local =
          dot(direction_itrf, station_node.GetCoordinateSystem().axes.q);
      const double z_local =
          dot(direction_itrf, station_node.GetCoordinateSystem().axes.r);

      const vector2r_t thetaphi =
          cart2thetaphi(vector3r_t{x_local, y_local, z_local});
      for (size_t freq_index = 0; freq_index < n_frequencies; ++freq_index) {
        adaptor(time_index, dir_index, freq_index) =
            aocommon::MC2x2F(element_response_->Response(
                response_parameters.frequencies[freq_index], thetaphi[0],
                thetaphi[1] + antenna_rotation_offset_));
      }
    }
  }
}

void DipoleElementModel::ApplyArrayFactor(
    aocommon::MC2x2F* buffer, std::span<const double> reference_frequencies,
    const StationNode& station_node,
    const response::ResponseParameters& response_parameters,
    const common::DirectionList& field_directions,
    const vector3r_t& phase_reference) const {
  const std::vector<vector3r_t> delta_directions = GetDeltaDirections(
      field_directions, reference_frequencies, response_parameters);

  ApplyStationArrayFactor(buffer, station_node, response_parameters,
                          delta_directions);

  ApplyPhaseReferenceCorrection(buffer, station_node, response_parameters,
                                delta_directions, phase_reference);
}

void DipoleElementModel::ApplyRotation(
    aocommon::MC2x2F* buffer, const StationNode& station_node,
    const response::ResponseParameters& response_parameters) const {
  const StationCoordinateSystem::Axes antenna_axes = TransformAxes(
      station_node.GetCoordinateSystem().axes, kLofarAntennaOrientation);
  // Rotation is always applied in order to mirror the previous point
  // response implementation.
  response::ApplyRotation(buffer, antenna_axes, response_parameters);
}

void DipoleElementModel::ApplyStationArrayFactor(
    aocommon::MC2x2F* buffer, const StationNode& station_node,
    const response::ResponseParameters& response_parameters,
    const std::vector<vector3r_t>& delta_directions) {
  const size_t total_size = response_parameters.GetTotalSize();

  // Get geometric response for delta directions.
  const std::vector<vector3r_t> global_element_positions = ToGlobal(
      station_node.GetCoordinateSystem(), station_node.GetChildPositions());

  const aocommon::UVector<std::complex<double>> geometric_response =
      BeamFormer::ComputeGeometricResponse(global_element_positions,
                                           delta_directions);

  std::array<float, 2> weight_sum = {0.0f, 0.0f};

  const std::vector<std::pair<bool, bool>>& enabled =
      station_node.GetChildEnabled();
  const size_t n_ant = enabled.size();

  // Accumulate weights.
  for (size_t idx = 0; idx < n_ant; ++idx) {
    weight_sum[0] += enabled[idx].first;
    weight_sum[1] += enabled[idx].second;
  }

  for (size_t response_index = 0; response_index < total_size;
       ++response_index) {
    std::complex<float> sum_xx = 0.0;
    std::complex<float> sum_yy = 0.0;

    for (size_t idx = 0; idx < n_ant; ++idx) {
      const double w_xx = enabled[idx].first;
      const double w_yy = enabled[idx].second;

      const size_t geometric_index = idx * total_size + response_index;
      const std::complex<double> val = geometric_response[geometric_index];

      sum_xx += val * w_xx;
      sum_yy += val * w_yy;
    }

    buffer[response_index] =
        buffer[response_index] *
        aocommon::MC2x2FDiag(sum_xx / weight_sum[0], sum_yy / weight_sum[1]);
  }
}

void DipoleElementModel::ApplyPhaseReferenceCorrection(
    aocommon::MC2x2F* buffer, const StationNode& station_node,
    const response::ResponseParameters& response_parameters,
    const std::vector<vector3r_t>& delta_directions,
    const vector3r_t& phase_reference) {
  const size_t total_size = response_parameters.GetTotalSize();

  // Get geometric response for delta directions.
  const vector3r_t phase_reference_delta =
      station_node.GetCoordinateSystem().origin - phase_reference;

  // Get geometric response for pointing direction
  const aocommon::UVector<std::complex<double>> geometric_response =
      BeamFormer::ComputeGeometricResponse(std::span(&phase_reference_delta, 1),
                                           delta_directions);

  for (size_t idx = 0; idx < total_size; ++idx) {
    const std::complex<float> phasor(geometric_response[idx]);
    buffer[idx] = buffer[idx] * phasor;
  }
}

}  // namespace everybeam::elementmodel
