// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "meerkatelementmodel.h"

#include <xtensor/containers/xadapt.hpp>
#include <aocommon/imagecoordinates.h>

#include "dishresponse.h"
#include "response/responseparameters.h"

namespace everybeam::elementmodel {

const aocommon::UVector<double> kCoefficients = {
    1.0, -0.3514e-03, 0.5600e-07, -0.0474e-10, 0.00078e-13, 0.00019e-16};
const double kMaxRadiusArcMin = 71;
const double kReferenceFrequency = 1.278e9;

void MeerKatElementModel::ElementResponses(
    aocommon::MC2x2F* buffer, const StationNode& station_node,
    const response::ResponseParameters& response_parameters,
    const common::DirectionList& field_directions) const {
  const size_t n_times = response_parameters.times.size();
  const size_t n_directions = response_parameters.directions.Size();
  const size_t n_frequencies = response_parameters.frequencies.size();
  const size_t total_size = n_times * n_directions * n_frequencies;
  const std::array shape = {n_times, n_directions, n_frequencies};

  xt::xtensor_adaptor adaptor =
      xt::adapt(buffer, total_size, xt::no_ownership(), shape);

  aocommon::UVector<double> angles_rad(n_directions);

  for (size_t i = 0; i < n_times; ++i) {
    const std::pair<double, double> pointing = field_directions.ToJ2000(
        response_parameters.times[i])[response_parameters.field_id];
    std::span<const std::pair<double, double>> directions_j2000 =
        response_parameters.directions.ToJ2000(response_parameters.times[i]);

    for (size_t j = 0; j < n_directions; ++j) {
      angles_rad[j] = aocommon::ImageCoordinates::AngularDistance<double>(
          directions_j2000[j].first, directions_j2000[j].second, pointing.first,
          pointing.second);
    }

    CalculateDishResponses(&adaptor(i, 0, 0), angles_rad,
                           response_parameters.frequencies, kCoefficients,
                           kMaxRadiusArcMin, kReferenceFrequency);
  }
}

}  // namespace everybeam::elementmodel
