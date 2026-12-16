// Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include <boost/test/unit_test.hpp>
#include <boost/test/tools/floating_point_comparison.hpp>

#include "config.h"
#include "../everybeam.h"
#include "../load.h"
#include "../beammode.h"
#include "../msreadutils.h"
#include "../options.h"
#include "../griddedresponse/phasedarraygrid.h"
#include "../elementresponse.h"
#include "../station.h"
#include "../common/types.h"
#include "../telescope/lofar.h"
#include "pointresponse/pointresponse.h"
#include "common/casautils.h"

#include <complex>
#include <cmath>

#include <aocommon/matrix2x2.h>

#include <casacore/ms/MeasurementSets/MSFieldColumns.h>
#include <casacore/ms/MeasurementSets/MSSpWindowColumns.h>

using everybeam::dot;
using everybeam::ElementResponseModel;
using everybeam::Load;
using everybeam::Options;
using everybeam::Station;
using everybeam::StationCoordinateSystem;
using everybeam::StationNode;
using everybeam::vector3r_t;
using everybeam::griddedresponse::GriddedResponse;
using everybeam::griddedresponse::PhasedArrayGrid;
using everybeam::telescope::LOFAR;
using everybeam::telescope::Telescope;

BOOST_AUTO_TEST_SUITE(lofar_lba)

namespace {
// Properties extracted from MS
const double kTime = 4.92183348e+09;
const double kFrequency = 57812500.0;
const double kRa = -1.44194878;
const double kDec = 0.85078091;

// Properties of grid
const std::size_t kWidth = 4;
const std::size_t kHeight = 4;
const double kDl = 0.5 * M_PI / 180.0;
const double kDm = 0.5 * M_PI / 180.0;
const double kShiftL = 0.0;
const double kShiftM = 0.0;

const aocommon::CoordinateSystem kCoordinateSystem = {
    kWidth, kHeight, kRa, kDec, kDl, kDm, kShiftL, kShiftM};
}  // namespace

const vector3r_t kNcp =
    everybeam::coords::ITRFDirection(vector3r_t{0.0, 0.0, 1.0}).at(kTime);

BOOST_AUTO_TEST_CASE(test_hamaker) {
  Options options;
  options.element_response_model = ElementResponseModel::kHamaker;

  // Load LOFAR Telescope
  std::unique_ptr<Telescope> telescope = Load(LOFAR_LBA_MOCK_MS, options);

  // Assert if we indeed have a LOFAR pointer
  BOOST_CHECK(nullptr != dynamic_cast<LOFAR*>(telescope.get()));

  // Assert if the number of stations is correct
  BOOST_CHECK_EQUAL(telescope->GetNrStations(), size_t{37});

  // Assert if GetStation(stationd_id) behaves properly
  const LOFAR& lofartelescope = static_cast<const LOFAR&>(*telescope.get());
  BOOST_CHECK_EQUAL(lofartelescope.GetStation(0).GetName(), "CS001LBA");

  // Assert homegeneity
  BOOST_CHECK(!telescope->IsHomogeneous());

  // Reference solution obtained with commit sha
  // 70a286e7dace4616417b0e973a624477f15c9ce3
  //
  // Compute element response for station 19
  // Direction corresponds to the ITRF direction of one of the pixels
  vector3r_t direction = {0.663096, -0.0590573, 0.746199};
  aocommon::MC2x2 target_element_response(
      {-0.802669, 0.00378276}, {-0.577012, 0.000892636},
      {-0.586008, 0.00549141}, {0.805793, -0.00504886});

  const Station& station = lofartelescope.GetStation(19);
  aocommon::MC2x2 element_response;
  station.ComputeElementResponse(&element_response, kTime,
                                 std::span(&kFrequency, 1), direction, false,
                                 true, kNcp);

  for (size_t i = 0; i != 4; ++i) {
    BOOST_CHECK(std::abs(element_response.Get(i) -
                         target_element_response.Get(i)) < 1e-6);
  }

  // Compute station response for station 31 (see also python/test)
  const Station& station31 = lofartelescope.GetStation(31);

  // Channel frequency of channel 4 (3 given zero-based indexing)
  double freq4 = lofartelescope.GetChannelFrequency(3);
  vector3r_t direction_s31 = {0.667806, -0.0770635, 0.740335};
  vector3r_t station0_dir = {0.655743, -0.0670973, 0.751996};
  aocommon::MC2x2 station31_response;
  station31.Response(&station31_response, kTime, std::span(&freq4, 1),
                     direction_s31, std::span(&freq4, 1), station0_dir,
                     station0_dir, true, kNcp);

  aocommon::MC2x2 target_station_response(
      {-0.71383788, 0.00612506}, {-0.4903527, 0.00171652},
      {-0.502122, 0.00821683}, {0.7184408, -0.00821723});

  for (size_t i = 0; i != 4; ++i) {
    BOOST_CHECK(std::abs(station31_response.Get(i) -
                         target_station_response.Get(i)) < 1e-6);
  }

  // Gridded response
  std::unique_ptr<GriddedResponse> grid_response =
      telescope->GetGriddedResponse(kCoordinateSystem);
  BOOST_CHECK(nullptr != dynamic_cast<PhasedArrayGrid*>(grid_response.get()));

  // Define buffer and get gridded responses
  std::vector<std::complex<float>> antenna_buffer_single(
      grid_response->GetStationBufferSize(1));

  grid_response->Response(everybeam::BeamMode::kFull,
                          antenna_buffer_single.data(), kTime, kFrequency, 31,
                          0);

  // Compare with everybeam at pixel (1, 3), reference solution obtained with
  // everybeam at commit sha 70a286e7dace4616417b0e973a624477f15c9ce3
  std::vector<std::complex<float>> everybeam_ref_p13 = {
      {-0.77199, 0.00214581},
      {-0.529293, -0.00127649},
      {-0.541472, 0.0053149},
      {0.775696, -0.00369905}};

  std::size_t offset_13 = (3 + 1 * kWidth) * 4;
  for (std::size_t i = 0; i < 4; ++i) {
    BOOST_CHECK(std::abs(antenna_buffer_single[offset_13 + i] -
                         everybeam_ref_p13[i]) < 1.0e-6);
  }
}

BOOST_AUTO_TEST_CASE(lba_multi_freq_compare) {
  // Setup.
  Options options;
  options.use_channel_frequency = false;
  options.element_response_model = ElementResponseModel::kHamaker;

  // Load LOFAR Telescope
  std::unique_ptr<Telescope> telescope = Load(LOFAR_LBA_MOCK_MS, options);
  std::unique_ptr<everybeam::pointresponse::PointResponse> point_response =
      telescope->GetPointResponse(kTime);
  const vector3r_t direction = {0.663096, -0.0590573, 0.746199};
  const std::vector<double> frequency_list({kFrequency, kFrequency + 2000});

  std::vector<aocommon::MC2x2> multi_buffer(frequency_list.size());
  std::vector<aocommon::MC2x2> single_buffer(frequency_list.size());

  point_response->Response(multi_buffer.data(), everybeam::BeamMode::kFull, 19,
                           frequency_list, direction);

  // Check full response.
  for (size_t f = 0; f < frequency_list.size(); f++) {
    point_response->Response(single_buffer.data(), everybeam::BeamMode::kFull,
                             19, std::span(&frequency_list[f], 1), direction);

    for (size_t i = 0; i != 4; ++i) {
      BOOST_CHECK_CLOSE(multi_buffer[f].Get(i), single_buffer[0].Get(i), 1e-6);
    }
  }

  // Setup.
  point_response->Response(multi_buffer.data(),
                           everybeam::BeamMode::kArrayFactor, 19,
                           frequency_list, direction);

  // Check array factor.
  for (size_t f = 0; f < frequency_list.size(); f++) {
    point_response->Response(single_buffer.data(),
                             everybeam::BeamMode::kArrayFactor, 19,
                             std::span(&frequency_list[f], 1), direction);

    for (size_t i = 0; i != 4; ++i) {
      BOOST_CHECK_CLOSE(multi_buffer[f].Get(i), single_buffer[0].Get(i), 1e-6);
    }
  }

  // Setup.
  point_response->Response(multi_buffer.data(), everybeam::BeamMode::kElement,
                           19, frequency_list, direction);
  // Check element response.
  for (size_t f = 0; f < frequency_list.size(); f++) {
    point_response->Response(single_buffer.data(),
                             everybeam::BeamMode::kElement, 19,
                             std::span(&frequency_list[f], 1), direction);

    for (size_t i = 0; i != 4; ++i) {
      BOOST_CHECK_CLOSE(multi_buffer[f].Get(i), single_buffer[0].Get(i), 1e-6);
    }
  }
}

BOOST_AUTO_TEST_CASE(test_lobes) {
  Options options;
  // Effectively, all the computations will be done as if the Hamaker model was
  // chosen except for station 20 (CS302LBA)
  options.element_response_model = ElementResponseModel::kLOBES;
  options.coeff_path = LOBES_COEFF_PATH;

  casacore::MeasurementSet ms(LOFAR_LBA_MOCK_MS);

  // Load LOFAR Telescope
  std::unique_ptr<Telescope> telescope = Load(ms, options);

  // Extract Station 20, should be station CS302LBA
  const LOFAR& lofartelescope = static_cast<const LOFAR&>(*telescope.get());
  BOOST_CHECK_EQUAL(lofartelescope.GetStation(20).GetName(), "CS302LBA");

  // Gridded response
  std::unique_ptr<GriddedResponse> grid_response =
      telescope->GetGriddedResponse(kCoordinateSystem);

  // Define buffer and get gridded responses
  std::vector<std::complex<float>> antenna_buffer_single(
      grid_response->GetStationBufferSize(1));

  // Get the gridded response for station 20 (of course!)
  grid_response->Response(everybeam::BeamMode::kFull,
                          antenna_buffer_single.data(), kTime, kFrequency, 20,
                          0);

  // Compare with everybeam at pixel (1, 3). This solution only is a "reference"
  // certainly not a "ground-truth"
  std::vector<std::complex<float>> everybeam_ref_p13 = {{-3.56428, -1.98865},
                                                        {-2.443, -1.37358},
                                                        {-2.54935, -1.35138},
                                                        {3.63214, 1.9587}};

  std::size_t offset_13 = (3 + 1 * kWidth) * 4;
  for (std::size_t i = 0; i < 4; ++i) {
    // relative tolerance is 5.0e-1%, so 5.0e-3
    BOOST_CHECK_CLOSE(antenna_buffer_single[offset_13 + i],
                      everybeam_ref_p13[i], 5.0e-1);
  }
}

vector3r_t TransformToFieldCoordinates_vec3(
    const vector3r_t& position, const StationCoordinateSystem::Axes& axes) {
  return {dot(position, axes.p), dot(position, axes.q), dot(position, axes.r)};
}

void ReadAntennaFieldLofar(StationNode& antenna, const casacore::Table& table,
                           unsigned int id) {
  casacore::ScalarColumn<casacore::String> column_name(table, "NAME");
  casacore::ArrayQuantColumn<double> column_offset(table, "ELEMENT_OFFSET",
                                                   "m");
  casacore::ArrayColumn<bool> column_flag(table, "ELEMENT_FLAG");

  const std::string& name = column_name(id);

  // Read element offsets and flags.
  casacore::Matrix<casacore::Quantity> aips_offset = column_offset(id);
  if (!aips_offset.shape().isEqual(
          casacore::IPosition(2, 3, aips_offset.ncolumn()))) {
    throw std::runtime_error(
        "EveryBeam: aips_offset shape mismatch in input table.");
  }

  casacore::Matrix<bool> aips_flag = column_flag(id);
  if (!aips_flag.shape().isEqual(
          casacore::IPosition(2, 2, aips_offset.ncolumn()))) {
    throw std::runtime_error(
        "EveryBeam: aips_flag shape mismatch in input table.");
  }

  if (name != "LBA")
    throw std::runtime_error("EveryBeam: Only LBA is currently supported.");

  // Set element positions.
  for (size_t i = 0; i < aips_offset.ncolumn(); ++i) {
    vector3r_t element_position = {aips_offset(0, i).getValue(),
                                   aips_offset(1, i).getValue(),
                                   aips_offset(2, i).getValue()};
    element_position = TransformToFieldCoordinates_vec3(
        element_position, antenna.GetCoordinateSystem().axes);
    antenna.AddChild(element_position, !aips_flag(0, i), !aips_flag(0, i));
  }
}

StationNode ReadSingleStationNode(const casacore::MeasurementSet& ms,
                                  unsigned int id) {
  casacore::ROMSAntennaColumns antenna(ms.antenna());
  assert(antenna.nrow() > id);
  if (antenna.flagRow()(id)) {
    throw std::runtime_error(
        "EveryBeam: Antenna row is flagged in measurement set.");
  }

  casacore::Table tab_field =
      everybeam::common::GetSubTable(ms, "LOFAR_ANTENNA_FIELD");
  tab_field = tab_field(tab_field.col("ANTENNA_ID") == id);

  StationCoordinateSystem coordinate_system =
      everybeam::common::ReadCoordinateSystem(tab_field, 0);
  StationNode output(coordinate_system, antenna.name()(id));

  for (size_t i = 0; i < tab_field.nrow(); ++i) {
    ReadAntennaFieldLofar(output, tab_field, i);
  }
  return output;
}

BOOST_AUTO_TEST_CASE(test_create_telescope) {
  // Test CreateTelescope by first reading all relevant info from the test MS,
  // then use that to construct a telescope class without the constructor
  // needing to know about the measurement set.

  using namespace everybeam;
  // Load measurement set
  casacore::MeasurementSet ms(LOFAR_LBA_MOCK_MS);
  // Prepare options
  Options options;
  options.element_response_model = ElementResponseModel::kHamaker;
  options.coeff_path = LOBES_COEFF_PATH;

  std::unique_ptr<telescope::Telescope> telescope_ms =
      Load(LOFAR_LBA_MOCK_MS, options);

  std::unique_ptr<GriddedResponse> grid_response_ms =
      telescope_ms->GetGriddedResponse(kCoordinateSystem);
  std::vector<std::complex<float>> antenna_buffer_single_ms(
      grid_response_ms->GetStationBufferSize(1));
  grid_response_ms->Response(everybeam::BeamMode::kFull,
                             antenna_buffer_single_ms.data(), kTime, kFrequency,
                             20, 0);

  // Extract station positions
  std::vector<std::array<double, 3>> station_positions;
  {
    casacore::MSAntenna antenna_table(ms.antenna());
    casacore::MSAntennaColumns antennaCols(antenna_table);

    const size_t n_antennas = antenna_table.nrow();
    station_positions.reserve(n_antennas);

    for (size_t i = 0; i < n_antennas; ++i) {
      casacore::Vector<double> pos = antennaCols.position()(i);
      station_positions.push_back({pos[0], pos[1], pos[2]});
    }
  }

  // Extract frequencies
  std::vector<double> frequencies;
  {
    casacore::MSSpectralWindow spw_table(ms.spectralWindow());
    casacore::MSSpWindowColumns spwCols(spw_table);
    casacore::Array<double> chan_freqs;
    spwCols.chanFreq().getColumn(chan_freqs);
    const auto& freq_vec = chan_freqs.tovector();
    frequencies.insert(frequencies.end(), freq_vec.begin(), freq_vec.end());
  }
  // Extract delay direction
  std::vector<std::array<double, 2>> delay_direction;
  {
    casacore::MSField field_table(ms.field());
    casacore::MSFieldColumns fieldCols(field_table);
    casacore::Array<double> phase_dir;
    fieldCols.phaseDir().getColumn(phase_dir);
    const auto* data_ptr = phase_dir.data();
    delay_direction = {{data_ptr[0], data_ptr[1]}};
  }
  // Use same for tile beam direction
  const size_t num_stations = ms.antenna().nrow();
  std::array<double, 2> tile_beam_direction = delay_direction[0];
  // Construct station_tree
  StationNode station_tree;
  for (size_t i = 0; i < num_stations; ++i) {
    const auto& station_node = ReadSingleStationNode(ms, i);
    station_tree.AddChild(ReadSingleStationNode(ms, i), station_positions[i]);
  }

  // Create telescope manually
  std::unique_ptr<telescope::Telescope> telescope =
      CreateTelescope(TelescopeType::kLofarTelescope, options, station_tree,
                      delay_direction, tile_beam_direction);
  BOOST_CHECK(telescope->GetNrStations() == station_positions.size());
  // Gridded response
  std::unique_ptr<GriddedResponse> grid_response =
      telescope->GetGriddedResponse(kCoordinateSystem);
  BOOST_CHECK(nullptr != dynamic_cast<PhasedArrayGrid*>(grid_response.get()));
  std::vector<std::complex<float>> antenna_buffer_single(
      grid_response->GetStationBufferSize(1));

  grid_response->Response(everybeam::BeamMode::kFull,
                          antenna_buffer_single.data(), kTime, kFrequency, 20,
                          0);

  //
  // Compare station positions
  //
  auto& ms_lofar =
      dynamic_cast<everybeam::telescope::PhasedArray&>(*telescope_ms);
  auto& custom_lofar =
      dynamic_cast<everybeam::telescope::PhasedArray&>(*telescope);

  BOOST_REQUIRE_EQUAL(ms_lofar.GetNrStations(), custom_lofar.GetNrStations());

  const double pos_tol = 1e-6;

  for (std::size_t i = 0; i < ms_lofar.GetNrStations(); ++i) {
    const auto& ms_pos = ms_lofar.GetStation(i).GetPosition();
    const auto& custom_pos = custom_lofar.GetStation(i).GetPosition();
    for (int d = 0; d < 3; ++d) {
      BOOST_CHECK_CLOSE(ms_pos[d], custom_pos[d], pos_tol);
    }
  }

  //
  // Verify the gridded response is the same
  //
  BOOST_REQUIRE_EQUAL(antenna_buffer_single.size(),
                      antenna_buffer_single_ms.size());
  const float tol = 1e-5;
  for (size_t i = 0; i < antenna_buffer_single.size(); ++i) {
    BOOST_CHECK_CLOSE(antenna_buffer_single[i], antenna_buffer_single_ms[i],
                      tol);
  }
}

BOOST_AUTO_TEST_CASE(lba_new_implementation_compare) {
  // Setup.
  Options options;
  options.use_channel_frequency = true;
  options.element_response_model = ElementResponseModel::kHamaker;

  // Load LOFAR LBA Telescope
  casacore::MeasurementSet ms(LOFAR_LBA_MOCK_MS);
  const std::unique_ptr<everybeam::Telescope> telescope =
      everybeam::LoadTelescope(ms, Options());
  const std::unique_ptr<everybeam::Telescope> old_telescope =
      everybeam::LoadOldTelescope(ms, options);

  const std::vector<double> times({kTime, kTime + 60});
  std::vector<everybeam::TimeCache> time_caches;
  std::vector<everybeam::TimeCache> old_time_caches;
  time_caches.reserve(times.size());
  old_time_caches.reserve(times.size());

  for (double time : times) {
    time_caches.push_back(CreateTimeCache(time, *telescope));
    old_time_caches.push_back(CreateTimeCache(time, *old_telescope));
  }

  const std::vector<vector3r_t> directions = {{0.663096, -0.0590573, 0.746199},
                                              {0.673096, -0.0590573, 0.746199}};
  const std::vector<double> frequencies({kFrequency, kFrequency + 2000});

  const size_t buffer_size =
      times.size() * directions.size() * frequencies.size();

  std::vector<aocommon::MC2x2F> new_buffer(buffer_size);
  std::vector<aocommon::MC2x2F> old_buffer(buffer_size);

  // Compare array factor.
  constexpr size_t station_index = 19;
  everybeam::StationResponse(
      everybeam::BeamMode::kArrayFactor, new_buffer.data(), *telescope,
      time_caches, directions, frequencies, 0, std::span(&station_index, 1));
  everybeam::StationResponse(everybeam::BeamMode::kArrayFactor,
                             old_buffer.data(), *old_telescope, old_time_caches,
                             directions, frequencies, 0,
                             std::span(&station_index, 1));

  for (size_t f = 0; f < buffer_size; f++) {
    for (size_t i = 0; i != 4; ++i) {
      BOOST_CHECK_CLOSE(new_buffer[f].Get(i), old_buffer[f].Get(i), 1e-4);
    }
  }

  // Compare element response.
  everybeam::StationResponse(everybeam::BeamMode::kElement, new_buffer.data(),
                             *telescope, time_caches, directions, frequencies,
                             0, std::span(&station_index, 1));
  everybeam::StationResponse(everybeam::BeamMode::kElement, old_buffer.data(),
                             *old_telescope, old_time_caches, directions,
                             frequencies, 0, std::span(&station_index, 1));

  for (size_t f = 0; f < buffer_size; f++) {
    for (size_t i = 0; i != 4; ++i) {
      BOOST_CHECK_CLOSE(new_buffer[f].Get(i), old_buffer[f].Get(i), 1e-4);
    }
  }

  // Compare full response.
  everybeam::StationResponse(everybeam::BeamMode::kFull, new_buffer.data(),
                             *telescope, time_caches, directions, frequencies,
                             0, std::span(&station_index, 1));
  everybeam::StationResponse(everybeam::BeamMode::kFull, old_buffer.data(),
                             *old_telescope, old_time_caches, directions,
                             frequencies, 0, std::span(&station_index, 1));

  for (size_t f = 0; f < buffer_size; f++) {
    for (size_t i = 0; i != 4; ++i) {
      BOOST_CHECK_CLOSE(new_buffer[f].Get(i), old_buffer[f].Get(i), 1e-4);
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()
