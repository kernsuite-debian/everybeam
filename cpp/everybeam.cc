// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "everybeam.h"

#include <aocommon/uvector.h>
#include <xtensor/containers/xadapt.hpp>
#include <xtensor/views/xview.hpp>

#include "response/multistationresponse.h"
#include "response/singlestationresponse.h"
#include "pointresponse/phasedarraypoint.h"
#include "pointresponse/pointresponse.h"
#include "telescope/phasedarray.h"
#include "load/load_new.h"

namespace everybeam {

namespace {
std::vector<double> GetTimeValues(std::span<const TimeCache> time_caches) {
  std::vector<double> times;
  times.reserve(time_caches.size());

  for (const TimeCache& cache : time_caches) {
    times.push_back(cache.Time());
  }

  return times;
}

std::span<double> GetTimeSpan(std::span<const TimeCache> time_caches,
                              double& time, std::vector<double>& time_values) {
  if (time_caches.size() == 1) {
    time = time_caches[0].Time();
    return std::span<double>(&time, 1);
  }

  time_values = GetTimeValues(time_caches);

  return time_values;
}
}  // namespace

std::unique_ptr<Telescope> LoadTelescope(const casacore::MeasurementSet& ms,
                                         const Options& options) {
  return load::Load(ms, options);
}

std::unique_ptr<Telescope> LoadOldTelescope(const casacore::MeasurementSet& ms,
                                            const Options& options) {
  return load::LoadOldTelescope(ms, options);
}

void StationResponse(BeamMode beam_mode, aocommon::MC2x2F* buffer,
                     const Telescope& telescope,
                     std::span<const TimeCache> time_caches,
                     std::span<const std::pair<double, double>> directions,
                     std::span<const double> frequencies, size_t field_id,
                     std::span<const size_t> station_indices) {
  assert(!station_indices.empty());

  if (!telescope.GetOldTelescope()) {
    double time_if_single;
    std::vector<double> time_values_if_multiple;
    const std::span<double> times =
        GetTimeSpan(time_caches, time_if_single, time_values_if_multiple);

    response::ResponseParameters response_parameters(
        beam_mode, times, directions, frequencies, field_id);
    response::MultiStationResponse(buffer, telescope, response_parameters,
                                   station_indices);
    return;
  }

  const telescope::Telescope* old_telescope = telescope.GetOldTelescope();

  const size_t n_max_stations = old_telescope->GetNrStations();
  const size_t n_stations = station_indices.size();

  if (n_stations > n_max_stations) {
    throw std::runtime_error("Requesting more stations (" +
                             std::to_string(n_stations) + ") than available (" +
                             std::to_string(n_max_stations) + ")");
  }

  const size_t max_station_index =
      *std::max_element(station_indices.begin(), station_indices.end());
  if (max_station_index >= n_max_stations) {
    throw std::runtime_error("One or more of the requested station indices (" +
                             std::to_string(n_stations) +
                             ") are larger than the "
                             "number of available stations (" +
                             std::to_string(n_max_stations) + ")");
  }

  const size_t n_directions = directions.size();
  const size_t n_frequencies = frequencies.size();
  const size_t n_times = time_caches.size();
  const size_t total_size = n_stations * n_directions * n_frequencies * n_times;

  const std::array shape = {n_stations, n_times, n_directions, n_frequencies};

  // Adapt the output buffer into an xtensor adaptor.
  xt::xtensor_adaptor output_buffer =
      xt::adapt(buffer, total_size, xt::no_ownership(), shape);

  aocommon::UVector<aocommon::MC2x2F> response_buffer(n_stations *
                                                      n_frequencies);

  for (size_t time_index = 0; time_index < n_times; ++time_index) {
    pointresponse::PointResponse& point_response =
        time_caches[time_index].GetPointResponse();

    for (size_t station_array_index = 0; station_array_index != n_stations;
         ++station_array_index) {
      const size_t station_index = station_indices[station_array_index];
      for (size_t dir_index = 0; dir_index < n_directions; ++dir_index) {
        const double ra = directions[dir_index].first;
        const double dec = directions[dir_index].second;
        point_response.Response(beam_mode, response_buffer.data(), ra, dec,
                                frequencies, station_index, field_id);

        for (size_t freq_index = 0; freq_index < n_frequencies; ++freq_index) {
          output_buffer(station_array_index, time_index, dir_index,
                        freq_index) =
              aocommon::MC2x2F(response_buffer[freq_index]);
        }
      }
    }
  }
}

void StationResponse(BeamMode beam_mode, aocommon::MC2x2F* buffer,
                     const Telescope& telescope,
                     std::span<const TimeCache> time_caches,
                     std::span<const vector3r_t> directions,
                     std::span<const double> frequencies, size_t field_id,
                     std::span<const size_t> station_indices) {
  assert(!station_indices.empty());

  if (!telescope.GetOldTelescope()) {
    double time_if_single;
    std::vector<double> time_values_if_multiple;
    const std::span<double> times =
        GetTimeSpan(time_caches, time_if_single, time_values_if_multiple);

    response::ResponseParameters response_parameters(
        beam_mode, times, directions, frequencies, field_id);
    response::MultiStationResponse(buffer, telescope, response_parameters,
                                   station_indices);
    return;
  }

  const telescope::Telescope* old_telescope = telescope.GetOldTelescope();

  const size_t n_max_stations = old_telescope->GetNrStations();
  const size_t n_stations = station_indices.size();

  if (n_stations > n_max_stations) {
    throw std::runtime_error("Requesting more stations (" +
                             std::to_string(n_stations) + ") than available (" +
                             std::to_string(n_max_stations) + ")");
  }

  const size_t max_station_index =
      *std::max_element(station_indices.begin(), station_indices.end());
  if (max_station_index >= n_max_stations) {
    throw std::runtime_error("One or more of the requested station indices (" +
                             std::to_string(n_stations) +
                             ") are larger than the "
                             "number of available stations (" +
                             std::to_string(n_max_stations) + ")");
  }

  const size_t n_directions = directions.size();
  const size_t n_frequencies = frequencies.size();
  const size_t n_times = time_caches.size();
  const size_t total_size = n_stations * n_directions * n_frequencies * n_times;

  const std::array shape = {n_stations, n_times, n_directions, n_frequencies};

  // Adapt the output buffer into an xtensor adaptor.
  xt::xtensor_adaptor output_buffer =
      xt::adapt(buffer, total_size, xt::no_ownership(), shape);

  aocommon::UVector<aocommon::MC2x2> response_buffer(n_frequencies);

  for (size_t time_index = 0; time_index < n_times; ++time_index) {
    pointresponse::PointResponse& point_response =
        time_caches[time_index].GetPointResponse();

    for (size_t station_array_index = 0; station_array_index != n_stations;
         ++station_array_index) {
      const size_t station_index = station_indices[station_array_index];
      for (size_t dir_index = 0; dir_index < n_directions; ++dir_index) {
        point_response.Response(response_buffer.data(), beam_mode,
                                station_index, frequencies,
                                directions[dir_index]);

        for (size_t freq_index = 0; freq_index < n_frequencies; ++freq_index) {
          output_buffer(station_array_index, time_index, dir_index,
                        freq_index) =
              aocommon::MC2x2F(response_buffer[freq_index]);
        }
      }
    }
  }
}

void SpecificElementResponse(
    aocommon::MC2x2F* buffer, const Telescope& telescope,
    std::span<const TimeCache> time_caches,
    std::span<const std::pair<double, double>> directions,
    std::span<const double> frequencies, size_t field_id, size_t station_id,
    size_t element_id) {
  throw std::runtime_error(
      "EveryBeam: SpecificElementResponse with J2000 directions is not yet "
      "implemented.");
}

void SpecificElementResponse(aocommon::MC2x2F* buffer,
                             const Telescope& telescope,
                             std::span<const TimeCache> time_caches,
                             std::span<const vector3r_t> directions,
                             std::span<const double> frequencies,
                             size_t field_id, size_t station_id,
                             size_t element_id) {
  auto phased_array_pointer =
      dynamic_cast<const telescope::PhasedArray*>(telescope.GetOldTelescope());
  if (!phased_array_pointer) {
    throw std::runtime_error(
        "EveryBeam: SpecificElementResponse only supports phased array "
        "telescopes.");
  }

  const size_t n_directions = directions.size();
  const size_t n_frequencies = frequencies.size();
  const size_t n_times = time_caches.size();
  const size_t total_size = n_directions * n_frequencies * n_times;

  const std::array shape = {n_times, n_directions, n_frequencies};

  // Adapt the output buffer into an xtensor adaptor.
  xt::xtensor_adaptor output_buffer =
      xt::adapt(buffer, total_size, xt::no_ownership(), shape);

  aocommon::UVector<aocommon::MC2x2> response_buffer(n_frequencies);

  for (size_t time_index = 0; time_index < n_times; ++time_index) {
    pointresponse::PhasedArrayPoint& point_response =
        dynamic_cast<pointresponse::PhasedArrayPoint&>(
            time_caches[time_index].GetPointResponse());

    for (size_t dir_index = 0; dir_index < n_directions; ++dir_index) {
      point_response.ElementResponse(response_buffer.data(), station_id,
                                     frequencies, directions[dir_index],
                                     element_id);

      for (size_t freq_index = 0; freq_index < n_frequencies; ++freq_index) {
        output_buffer(time_index, dir_index, freq_index) =
            aocommon::MC2x2F(response_buffer[freq_index]);
      }
    }
  }
}

}  // namespace everybeam
