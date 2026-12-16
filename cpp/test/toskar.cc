// Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "../telescope/oskar.h"
#include "../oskar/oskarelementresponse.h"

#include <complex>
#include <chrono>
#include <cmath>
#include <filesystem>

#include <boost/test/unit_test.hpp>

#include <casacore/tables/TaQL/TableParse.h>

#include "../beammode.h"
#include "../beamnormalisationmode.h"
#include "../common/casautils.h"
#include "../elementresponse.h"
#include "../griddedresponse/phasedarraygrid.h"
#include "../load.h"
#include "../options.h"
#include "../pointresponse/phasedarraypoint.h"
#include "../station.h"

#include "config.h"
#include "testcommon.h"

using everybeam::BeamMode;
using everybeam::BeamNormalisationMode;
using everybeam::ElementResponseModel;
using everybeam::Load;
using everybeam::Options;
using everybeam::Station;
using everybeam::StationCoordinateSystem;
using everybeam::StationNode;
using everybeam::griddedresponse::GriddedResponse;
using everybeam::griddedresponse::PhasedArrayGrid;
using everybeam::pointresponse::PhasedArrayPoint;
using everybeam::pointresponse::PointResponse;
using everybeam::telescope::OSKAR;
using everybeam::telescope::Telescope;
using everybeam::test::CheckCoordinateSystem;
using everybeam::test::CheckElementsClose;

namespace {
const everybeam::StationNode kEmptyStationTree;
const casacore::MDirection kDelayDirection =
    everybeam::common::RaDecToDirection(0.75, -0.5);
const casacore::Vector<double> kDelayVector =
    kDelayDirection.getValue().getValue();

void CheckChannelsAndDirection(const OSKAR& oskar) {
  // The constructor without MS does not store frequencies.
  BOOST_CHECK_EQUAL(oskar.GetNrChannels(), 0);
  // OSKAR never uses the subband frequency.
  BOOST_CHECK_EQUAL(oskar.GetSubbandFrequency(), 0.0);

  const casacore::Vector<double> delay_vector =
      oskar.GetDelayDirection().getValue().getValue();
  BOOST_CHECK_EQUAL_COLLECTIONS(delay_vector.begin(), delay_vector.end(),
                                kDelayVector.begin(), kDelayVector.end());

  // OSKAR does not support pre-applied corrections.
  BOOST_CHECK(oskar.GetPreappliedBeamMode() == BeamMode::kNone);
}

}  // namespace

class TemporaryMsFixture {
 private:
  static std::filesystem::path GenerateUniquePath() {
    const auto now = std::chrono::system_clock::now();
    const auto duration = now.time_since_epoch();
    const auto count = std::chrono::nanoseconds(duration).count();
    return std::filesystem::temp_directory_path() /
           ("everybeam_test_" + std::to_string(count));
  }

 public:
  TemporaryMsFixture() {
    std::filesystem::create_directories(kTempPath);

    // Ensure we copy only the MS directory name into the temporary directory
    std::filesystem::path src(OSKAR_MOCK_MS);
    std::filesystem::path dest = kTempPath / src.filename();

    std::filesystem::copy(src, dest, std::filesystem::copy_options::recursive);
  }

  ~TemporaryMsFixture() {
    std::filesystem::current_path(kWorkDir);
    if (std::filesystem::exists(kTempPath)) {
      std::filesystem::remove_all(kTempPath);
    }
  }

  std::filesystem::path kTempPath = GenerateUniquePath();
  const std::filesystem::path kWorkDir = std::filesystem::current_path();
};

BOOST_AUTO_TEST_SUITE(oskar)

BOOST_AUTO_TEST_CASE(constructor_default_options) {
  const Options options{
      .use_channel_frequency = true,
      .element_response_model = ElementResponseModel::kDefault};

  const OSKAR oskar(kEmptyStationTree, kDelayDirection, options);

  // Check the options in the created object.
  BOOST_CHECK(oskar.GetOptions().element_response_model ==
              ElementResponseModel::kOSKARDipoleCos);
  BOOST_CHECK_EQUAL(oskar.GetOptions().use_channel_frequency, true);

  CheckChannelsAndDirection(oskar);

  BOOST_CHECK(!oskar.IsHomogeneous());
}

BOOST_AUTO_TEST_CASE(constructor_custom_model) {
  const Options options{
      .use_channel_frequency = true,
      .element_response_model = ElementResponseModel::kOSKARSphericalWave};

  const OSKAR oskar(kEmptyStationTree, kDelayDirection, options);

  // Check the options in the created object.
  BOOST_CHECK(oskar.GetOptions().element_response_model ==
              ElementResponseModel::kOSKARSphericalWave);
  BOOST_CHECK_EQUAL(oskar.GetOptions().use_channel_frequency, true);

  CheckChannelsAndDirection(oskar);
}

BOOST_AUTO_TEST_CASE(constructor_invalid_use_channel_frequency) {
  const Options options{
      .use_channel_frequency = false,
      .element_response_model = ElementResponseModel::kDefault};

  BOOST_CHECK_THROW(OSKAR(kEmptyStationTree, kDelayDirection, options),
                    std::runtime_error);
}

BOOST_AUTO_TEST_CASE(constructor_station_tree) {
  // Create a station tree with two antennas.
  const std::array<StationCoordinateSystem, 2> kStationCoordinateSystems = {
      StationCoordinateSystem{.origin = {1.0, 1.0, 1.0},
                              .axes =
                                  {
                                      .p = {0.0, 1.0, 0.0},
                                      .q = {0.0, 0.0, 1.0},
                                      .r = {1.0, 0.0, 0.0},
                                  }},
      StationCoordinateSystem{.origin = {2.0, 2.0, 2.0},
                              .axes = {
                                  .p = {0.0, 0.0, 1.0},
                                  .q = {1.0, 0.0, 0.0},
                                  .r = {0.0, 1.0, 0.0},
                              }}};
  const std::string kStation1Name = "";  // empty name to test automatic naming
  const std::string kStation2Name = "test_station2";

  const std::array<double, 3> kStation1Position{10.0, 0.0, 0.0};
  const std::array<double, 3> kStation2Position{0.0, 10.0, 0.0};
  const std::vector<std::array<double, 3>> kAntennaPositions1{
      {1.0e6, 1.1e6, 1.2e6}, {1.3e6, 1.4e6, 1.5e6}, {1.6e6, 1.7e6, 1.8e6}};
  const std::vector<std::array<double, 3>> kAntennaPositions2{
      {2.0e6, 2.1e6, 2.2e6}, {2.3e6, 2.4e6, 2.5e6}, {2.6e6, 2.7e6, 2.8e6}};
  const std::vector<std::vector<std::array<double, 3>>> kTransformedPositions{
      {{1.1e6, 1.2e6, 1.0e6}, {1.4e6, 1.5e6, 1.3e6}, {1.7e6, 1.8e6, 1.6e6}},
      {{2.2e6, 2.0e6, 2.1e6}, {2.5e6, 2.3e6, 2.4e6}, {2.8e6, 2.6e6, 2.7e6}}};

  everybeam::StationNode station1_node(kStationCoordinateSystems[0],
                                       kStation1Name);
  everybeam::StationNode station2_node(kStationCoordinateSystems[1],
                                       kStation2Name);

  for (std::size_t i = 0; i < 3; ++i) {
    station1_node.AddChild(kAntennaPositions1[i], true, false);
    station2_node.AddChild(kAntennaPositions2[i], false, true);
  }

  everybeam::StationNode root_node;
  root_node.AddChild(std::move(station1_node), kStation1Position);
  root_node.AddChild(std::move(station2_node), kStation2Position);

  const Options options{
      .use_channel_frequency = true,
      .element_response_model = ElementResponseModel::kDefault};

  const OSKAR oskar(root_node, kDelayDirection, options);

  // Check if two stations were created.
  BOOST_REQUIRE_EQUAL(oskar.GetNrStations(), 2);
  const Station& station1 = oskar.GetStation(0);
  BOOST_CHECK_EQUAL(station1.GetName(), "station0");  // automatic name
  BOOST_CHECK(station1.GetPosition() == kStation1Position);

  const Station& station2 = oskar.GetStation(1);
  BOOST_CHECK_EQUAL(station2.GetName(), kStation2Name);
  BOOST_CHECK(station2.GetPosition() == kStation2Position);

  std::array<const everybeam::BeamFormer*, 2> beam_formers = {
      dynamic_cast<const everybeam::BeamFormer*>(&station1.GetAntenna()),
      dynamic_cast<const everybeam::BeamFormer*>(&station2.GetAntenna())};

  for (std::size_t i = 0; i < 2; ++i) {
    BOOST_REQUIRE(beam_formers[i]);
    CheckCoordinateSystem(beam_formers[i]->GetCoordinateSystem(),
                          kStationCoordinateSystems[i]);
    BOOST_CHECK(beam_formers[i]->GetPhaseReferencePosition() ==
                kStationCoordinateSystems[i].origin);
    // At the station level, both polarizations are always enabled.
    BOOST_CHECK_EQUAL(beam_formers[i]->IsEnabled(0), true);
    BOOST_CHECK_EQUAL(beam_formers[i]->IsEnabled(1), true);

    BOOST_REQUIRE_EQUAL(beam_formers[i]->GetNrAntennas(), 3);

    // For station1, X polarization is enabled, Y disabled.
    // For station2, X polarization is disabled, Y enabled.
    const bool is_x_enabled = (i == 0);
    const bool is_y_enabled = (i != 0);

    for (std::size_t j = 0; j < 3; ++j) {
      CheckCoordinateSystem(
          beam_formers[i]->GetAntenna(j).GetCoordinateSystem(),
          StationCoordinateSystem(kTransformedPositions[i][j],
                                  StationCoordinateSystem::kIdentityAxes));
      CheckElementsClose(
          beam_formers[i]->GetAntenna(j).GetPhaseReferencePosition(),
          kTransformedPositions[i][j], 1.0e-6);
      BOOST_CHECK_EQUAL(beam_formers[i]->GetAntenna(j).IsEnabled(0),
                        is_x_enabled);
      BOOST_CHECK_EQUAL(beam_formers[i]->GetAntenna(j).IsEnabled(1),
                        is_y_enabled);
    }
  }
}

BOOST_AUTO_TEST_CASE(load) {
  Options options;
  options.element_response_model = ElementResponseModel::kOSKARSphericalWave;

  casacore::MeasurementSet ms(OSKAR_MOCK_MS);

  // Load OSKAR Telescope
  std::unique_ptr<Telescope> telescope = Load(ms, options);

  // Assert if we indeed have an OSKAR pointer
  BOOST_CHECK(nullptr != dynamic_cast<OSKAR*>(telescope.get()));

  // Assert if correct number of stations
  std::size_t nstations = 30;
  BOOST_CHECK_EQUAL(telescope->GetNrStations(), nstations);

  // Assert if GetStation(stationd_id) behaves properly
  const OSKAR& oskartelescope = static_cast<const OSKAR&>(*telescope.get());
  BOOST_CHECK_EQUAL(oskartelescope.GetStation(0).GetName(), "s0000");

  // Assert homegeneity
  BOOST_CHECK(!telescope->IsHomogeneous());

  // Properties extracted from MS
  double time = 4.45353e+09;
  double frequency = 5.0e+07;
  double ra(0.349066), dec(-0.523599);

  // Image properties
  constexpr std::size_t width = 16;
  constexpr std::size_t height = 16;
  double dl(0.5 * M_PI / 180.), dm(0.5 * M_PI / 180.), shift_l(0.), shift_m(0.);

  aocommon::CoordinateSystem coord_system;
  coord_system.width = width;
  coord_system.height = height;
  coord_system.ra = ra;
  coord_system.dec = dec;
  coord_system.dl = dl;
  coord_system.dm = dm;
  coord_system.l_shift = shift_l;
  coord_system.m_shift = shift_m;

  // Get GriddedResponse pointer
  std::unique_ptr<GriddedResponse> grid_response =
      telescope->GetGriddedResponse(coord_system);
  BOOST_CHECK(nullptr != dynamic_cast<PhasedArrayGrid*>(grid_response.get()));

  // Define buffer and get gridded response (all stations)
  std::vector<std::complex<float>> antenna_buffer(
      grid_response->GetStationBufferSize(telescope->GetNrStations()));

  grid_response->ResponseAllStations(BeamMode::kFull, antenna_buffer.data(),
                                     time, frequency, 0);

  BOOST_CHECK_EQUAL(
      antenna_buffer.size(),
      std::size_t(telescope->GetNrStations() * width * height * 2 * 2));

  // Offset for pixels (8, 1), (8, 8), (5, 13) to check
  constexpr size_t offset_p81 = (1 + 8 * width) * 4;
  constexpr size_t offset_p88 = (8 + 8 * width) * 4;
  constexpr size_t offset_p513 = (13 + 5 * width) * 4;

  // Pixel (1, 8), values to be reproduced are
  constexpr std::array<std::complex<float>, 8> oskar_p81(
      {{-0.000770827, 0.00734416},
       {0.000108162, 0.000871187},
       {-0.000259571, 0.00107524},
       {0.000648075, -0.00719359}});
  for (std::size_t i = 0; i < 4; ++i) {
    BOOST_CHECK_LT(std::abs(antenna_buffer[offset_p81 + i] - oskar_p81[i]),
                   1e-6);
  }

  // Pixel (8, 8), values to be reproduced are
  constexpr std::array<std::complex<float>, 8> oskar_p88(
      {{-0.00115441, 0.00881435},
       {6.07546e-05, 0.0013592},
       {-0.000379462, 0.00158725},
       {0.000982019, -0.00856565}});

  // Get PointResponse pointer
  std::unique_ptr<PointResponse> point_response =
      telescope->GetPointResponse(time);
  BOOST_CHECK(nullptr != dynamic_cast<PhasedArrayPoint*>(point_response.get()));

  // Compute results via PointResponse (station 0)
  std::complex<float> point_buffer_single_station[4];
  point_response->Response(BeamMode::kFull, point_buffer_single_station,
                           coord_system.ra, coord_system.dec, frequency, 0, 0);

  for (std::size_t i = 0; i < 4; ++i) {
    BOOST_CHECK(std::abs(antenna_buffer[offset_p88 + i] - oskar_p88[i]) < 1e-6);
    BOOST_CHECK(std::abs(point_buffer_single_station[i] -
                         antenna_buffer[offset_p88 + i]) < 1e-6);
  }

  // Pixel (5, 13), values to be reproduced are
  std::vector<std::complex<float>> oskar_p513 = {{-0.00114459, 0.00757855},
                                                 {-4.72324e-06, 0.00138143},
                                                 {-0.000382852, 0.00158802},
                                                 {0.000975401, -0.00731452}};
  for (std::size_t i = 0; i < 4; ++i) {
    BOOST_CHECK(std::abs(antenna_buffer[offset_p513 + i] - oskar_p513[i]) <
                1e-6);
  }

  // Define buffer and get gridded response (all stations)
  std::vector<std::complex<float>> antenna_buffer_single(
      grid_response->GetStationBufferSize(1));

  // Get full beam response from station 5
  grid_response->Response(everybeam::BeamMode::kFull,
                          antenna_buffer_single.data(), time, frequency, 5, 0);
  // Check that results in antenna_buffer_single matches the relevant part in
  // antenna_buffer
  std::size_t offset_s5 = 5 * width * height * 4;
  for (std::size_t i = 0; i != antenna_buffer_single.size(); ++i) {
    BOOST_CHECK(std::abs(antenna_buffer[offset_s5 + i] -
                         antenna_buffer_single[i]) < 1e-6);
  }
}

BOOST_FIXTURE_TEST_CASE(load_transposed_phased_array, TemporaryMsFixture) {
  Options options;
  options.element_response_model = ElementResponseModel::kOSKARSphericalWave;

  std::filesystem::path temp_ms =
      kTempPath / std::filesystem::path(OSKAR_MOCK_MS).filename();

  const std::string query = "UPDATE " + temp_ms.string() +
                            "::PHASED_ARRAY "
                            "SET ELEMENT_OFFSET=transpose(ELEMENT_OFFSET), "
                            "ELEMENT_FLAG=transpose(ELEMENT_FLAG)";
  casacore::tableCommand(query);

  casacore::MeasurementSet ms(temp_ms.string());

  // Load OSKAR Telescope
  BOOST_CHECK_NO_THROW(Load(ms, options));
}

/**
 * @brief Check consistency of GriddedReponse with
 * BeamNormalisationMode::kAmplitude against PointResponse with
 * BeamNormalisationMode::kAmplitude
 */
BOOST_AUTO_TEST_CASE(beam_normalisations) {
  Options options;
  options.element_response_model = ElementResponseModel::kOSKARSphericalWave;
  options.beam_normalisation_mode = BeamNormalisationMode::kAmplitude;

  casacore::MeasurementSet ms(OSKAR_MOCK_MS);

  // Load LOFAR Telescope
  std::unique_ptr<Telescope> telescope = Load(ms, options);

  // Properties extracted from MS
  const double time = 4.45353e+09;
  const double frequency = 5.0e+07;
  const double ra(0.349066);
  const double dec(-0.523599);

  // Image properties
  std::size_t width(16), height(16);
  double dl(0.5 * M_PI / 180.), dm(0.5 * M_PI / 180.), shift_l(0.), shift_m(0.);

  aocommon::CoordinateSystem coord_system;
  coord_system.width = width;
  coord_system.height = height;
  coord_system.ra = ra;
  coord_system.dec = dec;
  coord_system.dl = dl;
  coord_system.dm = dm;
  coord_system.l_shift = shift_l;
  coord_system.m_shift = shift_m;

  // Get GriddedResponse pointer
  std::unique_ptr<GriddedResponse> grid_response =
      telescope->GetGriddedResponse(coord_system);

  // Get PointResponse pointer
  std::unique_ptr<PointResponse> point_response =
      telescope->GetPointResponse(time);

  // Define buffer and get gridded response (all stations)
  std::vector<std::complex<float>> antenna_buffer(
      grid_response->GetStationBufferSize(telescope->GetNrStations()));

  grid_response->ResponseAllStations(BeamMode::kFull, antenna_buffer.data(),
                                     time, frequency, 0);

  BOOST_CHECK_EQUAL(
      antenna_buffer.size(),
      std::size_t(telescope->GetNrStations() * width * height * 2 * 2));

  // Offset for center pixel (8, 8)
  const std::size_t offset_p88 = (8 + 8 * width) * 4;

  // Compute results via PointResponse (station 0)
  std::complex<float> point_buffer_single_station[4];
  point_response->Response(BeamMode::kFull, point_buffer_single_station,
                           coord_system.ra, coord_system.dec, frequency, 0, 0);

  for (std::size_t i = 0; i < 4; ++i) {
    BOOST_CHECK(std::abs(point_buffer_single_station[i] -
                         antenna_buffer[offset_p88 + i]) < 1e-6);
  }
}

BOOST_AUTO_TEST_CASE(element_response_dipole_real) {
  const double kFrequency = 1.0e8;
  const double kTheta = 1.0;
  const double kPhi = 0.5;
  const std::array<double, 4> expected_response_real = {
      -0.41647976019737187, 0.42110486572843914, 0.24931842416298652,
      0.84466475391726659};

  // Generate a response, using kTheta and kPhi.
  const everybeam::OSKARElementResponseDipole element_response;
  aocommon::MC2x2 response =
      element_response.Response(kFrequency, kTheta, kPhi);
  for (int i = 0; i < 4; ++i) {
    BOOST_CHECK_CLOSE(response.Get(i).real(), expected_response_real[i],
                      1.0e-4);
    BOOST_CHECK(std::abs(response.Get(i).imag()) < 1.0e-9);
  }

  // Check that the response is invertible.
  BOOST_CHECK(response.Invert());
}

BOOST_AUTO_TEST_SUITE_END()
