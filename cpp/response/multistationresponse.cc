// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "multistationresponse.h"

#include <algorithm>

#include <xtensor/containers/xadapt.hpp>
#include <xtensor/containers/xtensor.hpp>

#include "everybeam.h"
#include "singlestationresponse.h"

namespace everybeam::response {

void MultiStationResponse(aocommon::MC2x2F* buffer, const Telescope& telescope,
                          const ResponseParameters& response_parameters,
                          std::span<const size_t> station_indices) {
  const size_t n_stations = station_indices.size();
  const size_t n_directions = response_parameters.directions.Size();
  const size_t n_frequencies = response_parameters.frequencies.size();
  const size_t n_times = response_parameters.times.size();
  const size_t total_size = n_stations * n_directions * n_frequencies * n_times;
  const std::array shape = {n_stations, n_times, n_directions, n_frequencies};

  // Adapt the output buffer into an xtensor adaptor.
  xt::xtensor_adaptor output_buffer =
      xt::adapt(buffer, total_size, xt::no_ownership(), shape);

  if (telescope.IsHomogeneous()) {
    SingleStationResponse(output_buffer.begin(), telescope, response_parameters,
                          station_indices[0]);

    // Calculate size of a single station response.
    const size_t station_block_size = n_times * n_directions * n_frequencies;

    // Copy the computed response to all other stations.
    for (size_t station_index = 1; station_index < n_stations;
         ++station_index) {
      aocommon::MC2x2F* dest_ptr = &output_buffer(station_index, 0, 0, 0);
      std::copy_n(output_buffer.begin(), station_block_size, dest_ptr);
    }
  } else {
    // Heterogeneous case: compute per station.
    for (size_t station_index : station_indices) {
      SingleStationResponse(&output_buffer(station_index, 0, 0, 0), telescope,
                            response_parameters, station_index);
    }
  }
}

}  // namespace everybeam::response
