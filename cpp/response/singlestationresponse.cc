// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "singlestationresponse.h"

#include "stationnode.h"

namespace everybeam::response {

void SingleStationResponse(aocommon::MC2x2F* buffer, const Telescope& telescope,
                           const ResponseParameters& response_parameters,
                           size_t station_id) {
  const StationNode& station_node =
      telescope.GetStationTree().GetChildren()[station_id];

  const elementmodel::ElementModel& element_model = telescope.GetElementModel();

  // Compute the element response, if required.
  if (response_parameters.beam_mode == BeamMode::kElement ||
      response_parameters.beam_mode == BeamMode::kFull) {
    element_model.ElementResponses(buffer, station_node, response_parameters,
                                   telescope.GetFieldDirections());
  } else {
    // For BeamMode::kNone, set the buffer to unity values..
    // For BeamMode::kArrayFactor, set unity values before running
    // ApplyArrayFactor.
    std::fill_n(buffer, response_parameters.GetTotalSize(),
                aocommon::MC2x2F::Unity());
  }

  // Apply the array factor, if required.
  // Note that element_model.ApplyArrayFactor() may be empty.
  if (response_parameters.beam_mode == BeamMode::kArrayFactor ||
      response_parameters.beam_mode == BeamMode::kFull) {
    std::span<const double> reference_frequencies;
    // Avoid allocating the vector unnecessarily
    std::vector<double> subband_frequencies;
    if (telescope.GetOptions().use_channel_frequency) {
      reference_frequencies = response_parameters.frequencies;
    } else {
      subband_frequencies.assign(response_parameters.frequencies.size(),
                                 telescope.GetSubbandFrequency());
      reference_frequencies = subband_frequencies;
    }

    const vector3r_t& phase_reference =
        telescope.GetStationTree().GetChildPositions()[station_id];

    element_model.ApplyArrayFactor(
        buffer, reference_frequencies, station_node, response_parameters,
        telescope.GetFieldDirections(), phase_reference);
  }

  // Apply rotation, if required.
  // Note that element_model.ApplyRotation() may be empty.
  if (response_parameters.beam_mode == BeamMode::kElement ||
      response_parameters.beam_mode == BeamMode::kFull) {
    element_model.ApplyRotation(buffer, station_node, response_parameters);
  }
}

}  // namespace everybeam::response
