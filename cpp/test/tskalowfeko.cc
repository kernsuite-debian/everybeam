// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "../skalowelementbeam/skalowelementresponse.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "../beamformer.h"
#include "../common/casautils.h"
#include "../element.h"
#include "../load.h"
#include "../options.h"
#include "../station.h"
#include "../telescope/oskar.h"
#include "../telescope/phasedarray.h"
#include "../pointresponse/pointresponse.h"

using everybeam::SkaLowFekoCoefficients;
using everybeam::SkaLowFekoElementResponse;

namespace {

/// Creates a SkaLowFekoElementResponse object for use in tests.
struct ResponseFixture {
  ResponseFixture()
      : feko_element_response(SKA_LOW_FEKO_COEFF_PATH),
        first_feko_coefficients(
            *(feko_element_response.GetCoefficientsMap().begin()->second)) {}

  /// Object for use in tests.
  const SkaLowFekoElementResponse feko_element_response;

  /// Coefficients for the first frequency, which are often used in tests.
  const SkaLowFekoCoefficients& first_feko_coefficients;

  /// Frequencies for the files in SKA_LOW_FEKO_COEFF_PATH (in Hz).
  const std::vector<float> kExpectedFrequencies = {100.0e6, 103.125e6,
                                                   106.25e6};
};

}  // namespace

BOOST_AUTO_TEST_SUITE(skalowfeko)

BOOST_FIXTURE_TEST_CASE(frequencies, ResponseFixture) {
  BOOST_REQUIRE_EQUAL(feko_element_response.GetCoefficientsMap().size(),
                      kExpectedFrequencies.size());

  for (std::size_t i = 0; i < kExpectedFrequencies.size(); ++i) {
    auto it = feko_element_response.GetCoefficientsMap().begin();
    it = std::next(it, i);
    BOOST_CHECK_EQUAL(it->first, kExpectedFrequencies[i]);
  }
}

BOOST_FIXTURE_TEST_CASE(read_lmax, ResponseFixture) {
  BOOST_CHECK_EQUAL(first_feko_coefficients.GetLMax(), 5);
}

BOOST_FIXTURE_TEST_CASE(read_coefficients, ResponseFixture) {
  const size_t l_max = first_feko_coefficients.GetLMax();
  const size_t kNElements = (l_max + 1) * (l_max + 1) - 1;

  xt::xtensor<std::complex<double>, 2> coefficients =
      first_feko_coefficients.ReadCoefficients(0, l_max);
  BOOST_CHECK_EQUAL(coefficients.shape()[0], kNElements);
  BOOST_CHECK_EQUAL(coefficients.shape()[1], 4);
  // Just check that coefficient at (0,0) has reasonable magnitude
  BOOST_CHECK_GT(std::abs(coefficients(0, 0)), 1.0e-10);
  BOOST_CHECK_LT(std::abs(coefficients(0, 0)), 1.0);
}

BOOST_FIXTURE_TEST_CASE(read_coefficients_invalid_dimensions, ResponseFixture) {
  BOOST_CHECK_THROW(first_feko_coefficients.ReadCoefficients(0, -1),
                    std::runtime_error);
}

BOOST_FIXTURE_TEST_CASE(read_coefficients_invalid_lmax, ResponseFixture) {
  // Read actual lmax and request something beyond it
  const size_t file_lmax = first_feko_coefficients.GetLMax();
  const size_t kInvalidLMax = file_lmax + 10;  // Request more than available

  BOOST_CHECK_THROW(first_feko_coefficients.ReadCoefficients(0, kInvalidLMax),
                    std::runtime_error);
}

BOOST_FIXTURE_TEST_CASE(sum_coefficients, ResponseFixture) {
  // Read all coefficients for element 0 (no truncation).
  const size_t l_max = first_feko_coefficients.GetLMax();
  const xt::xtensor<std::complex<double>, 2>& coefficients =
      first_feko_coefficients.ReadCoefficients(0, l_max);

  // Compute sum of all coefficients.
  const std::complex<double> sum = xt::sum(coefficients, {0, 1})();

  // Check that the sum has a reasonable magnitude (not all zeros).
  BOOST_CHECK_GT(std::abs(sum), 0.01);
}

BOOST_FIXTURE_TEST_CASE(find_closest_coefficients, ResponseFixture) {
  const SkaLowFekoElementResponse& response = feko_element_response;
  auto find_closest_index = [&response](double frequency) {
    const SkaLowFekoCoefficients& coeffs =
        response.FindClosestCoefficients(frequency);
    std::size_t index = 0;
    for (auto& map_element : SkaLowFekoElementResponse::GetCoefficientsMap()) {
      if (map_element.second.get() == &coeffs) {
        break;
      }
      ++index;
    }
    return index;
  };

  // Test exact match, for all values.
  for (std::size_t i = 0; i < kExpectedFrequencies.size(); ++i) {
    BOOST_CHECK(find_closest_index(kExpectedFrequencies[i]) == i);
  }

  // Test before and after first element
  const std::size_t before_first =
      find_closest_index(kExpectedFrequencies.front() - 0.1);
  const std::size_t after_first =
      find_closest_index(kExpectedFrequencies.front() + 0.1);
  BOOST_CHECK(before_first == 0);
  BOOST_CHECK(after_first == 0);

  // Test before and after last element
  const std::size_t before_last =
      find_closest_index(kExpectedFrequencies.back() - 0.1);
  const std::size_t after_last =
      find_closest_index(kExpectedFrequencies.back() + 0.1);
  BOOST_CHECK(before_last == kExpectedFrequencies.size() - 1);
  BOOST_CHECK(after_last == kExpectedFrequencies.size() - 1);

  // Test midpoints between two frequencies.
  for (std::size_t i = 0; i < kExpectedFrequencies.size() - 1; ++i) {
    const float midpoint_frequency =
        (kExpectedFrequencies[i] + kExpectedFrequencies[i + 1]) / 2.0f;
    const std::size_t midpoint_index = find_closest_index(midpoint_frequency);
    // Either i or i+1 is acceptable.
    BOOST_CHECK(midpoint_index == i || midpoint_index == i + 1);
  }
}

BOOST_FIXTURE_TEST_CASE(element_response_calculation, ResponseFixture) {
  // Test that Response function can be called without crashing
  // Note: Full validation of the response values requires proper
  // understanding of the expected beam pattern
  const int element_id = 0;
  const double theta = M_PI / 4.0;  // 45 degrees
  const double phi = 0.0;
  for (double frequency : kExpectedFrequencies) {
    // This should not throw or crash
    BOOST_CHECK_NO_THROW(
        feko_element_response.Response(element_id, frequency, theta, phi));
  }
}

BOOST_FIXTURE_TEST_CASE(element_response_with_smaller_lmax_configuration,
                        ResponseFixture) {
  // Test that specifying an Lmax bigger then the one present in the
  // coefficients an exception is not thrown
  const size_t kHugeLMax = 500;
  // The LMax available in the test coefficients is 5
  const SkaLowFekoElementResponse smaller_lmax_response(SKA_LOW_FEKO_COEFF_PATH,
                                                        kHugeLMax);

  const int kElementId = 0;
  const double kFrequency = kExpectedFrequencies.front();
  const double kTheta = M_PI / 4.0;
  const double kPhi = 0.0;
  BOOST_CHECK_NO_THROW(
      smaller_lmax_response.Response(kElementId, kFrequency, kTheta, kPhi));
}

BOOST_FIXTURE_TEST_CASE(element_response_at_zenith, ResponseFixture) {
  // Test response value at zenith (theta = 0).
  const int kElementId = 0;
  const double kFrequency = kExpectedFrequencies[0];  // Start frequency
  const double kTheta = 0.0;
  const double kPhi = 0.0;

  const aocommon::MC2x2 response_zenith =
      feko_element_response.Response(kElementId, kFrequency, kTheta, kPhi);
  // Check that response is not all zeros
  bool has_nonzero = false;
  for (int i = 0; i < 4; ++i) {
    if (std::abs(response_zenith.Get(i)) > 1.0e-10) {
      has_nonzero = true;
      break;
    }
  }
  BOOST_CHECK(has_nonzero);
}

BOOST_FIXTURE_TEST_CASE(element_response_values, ResponseFixture) {
  // Test only valid element ID (0) since the data may not contain all elements.
  const int kElementId = 0;
  const double kFrequency = kExpectedFrequencies[0];  // Start frequency
  const double kTheta = M_PI / 4.0;                   // 45 degrees

  constexpr std::size_t kNResponses = 8;

  // Test at 45 degrees elevation, various azimuths.
  const std::vector<double> kThetas(kNResponses, kTheta);
  const std::array<double, kNResponses> kPhis = {
      0.0,  1.0 * M_PI / 4.0, 2.0 * M_PI / 4.0, 3.0 * M_PI / 4.0,
      M_PI, 5.0 * M_PI / 4.0, 6.0 * M_PI / 4.0, 7.0 * M_PI / 4.0};

  const std::array<aocommon::MC2x2, kNResponses> kExpectedResponses = {
      aocommon::MC2x2(
          std::complex<double>(0.1950270132940709, 0.39925054975309954),
          std::complex<double>(0.03744466661624865, 0.015703932222402392),
          std::complex<double>(-0.00575107969263793, 0.012593860497960558),
          std::complex<double>(-0.17909226855390134, -0.71137389782626748)),
      aocommon::MC2x2(
          std::complex<double>(0.26162744839215074, 0.35620732903143476),
          std::complex<double>(-0.016592244982825185, -0.4819820623468671),
          std::complex<double>(-0.18652367822737387, -0.27118877344460957),
          std::complex<double>(0.018482511691612157, -0.4531382384344943)),
      aocommon::MC2x2(
          std::complex<double>(-0.0030900770360378833, -0.07575155822977149),
          std::complex<double>(-0.07237621876831796, -0.8021044818805361),
          std::complex<double>(-0.23542648781866413, -0.5537214523942271),
          std::complex<double>(0.0050603122260678181, -0.12075927538183927)),
      aocommon::MC2x2(
          std::complex<double>(-0.11380429036365827, -0.3812025794821093),
          std::complex<double>(0.03138447553080932, -0.4441061621956064),
          std::complex<double>(-0.14823395399514913, -0.31897481103626846),
          std::complex<double>(-0.0401198059785099, 0.49985152182108483)),
      aocommon::MC2x2(
          std::complex<double>(-0.09218438611076375, -0.35264710993538845),
          std::complex<double>(0.0203011709472467, -0.05123717557816926),
          std::complex<double>(-0.05808906530672036, 0.068822784656334277),
          std::complex<double>(0.06376646783969632, 0.6113554205620797)),
      aocommon::MC2x2(
          std::complex<double>(-0.11644327803482148, -0.3972086451207879),
          std::complex<double>(0.013081463137069486, 0.42060231947274423),
          std::complex<double>(0.13280650713078945, 0.27058277151058963),
          std::complex<double>(-0.02241971529162428, 0.32867340222110475)),
      aocommon::MC2x2(
          std::complex<double>(0.04673859724609295, 0.025738994403213172),
          std::complex<double>(-0.008743970036856678, 0.7846694465427109),
          std::complex<double>(0.056196165948792627, 0.45450390929411466),
          std::complex<double>(0.058203602714635296, 0.059445803903843235)),
      aocommon::MC2x2(
          std::complex<double>(0.06984552930386159, 0.35038323441700714),
          std::complex<double>(-0.03292656126968755, 0.379240392226597),
          std::complex<double>(0.20321198541945895, 0.46224879391780371),
          std::complex<double>(-0.032197038461156006, -0.45859502839338673))};

  // Use the overload that computes all responses in one single call.
  const std::vector<aocommon::MC2x2> responses = feko_element_response.Response(
      kElementId, kFrequency, kThetas, kPhis, kPhis);
  BOOST_REQUIRE_EQUAL(responses.size(), kNResponses);

  for (size_t i = 0; i < kNResponses; ++i) {
    // Also use the overload that computes a single response.
    const double phi = i * (M_PI / 4.0);
    const aocommon::MC2x2 single_response =
        feko_element_response.Response(kElementId, kFrequency, kTheta, phi);

    // Check that each element matches expected value within tolerance
    for (int j = 0; j < 4; ++j) {
      BOOST_CHECK_CLOSE(std::real(single_response.Get(j)),
                        std::real(kExpectedResponses[i].Get(j)), 1.0e-5);
      BOOST_CHECK_CLOSE(std::imag(single_response.Get(j)),
                        std::imag(kExpectedResponses[i].Get(j)), 1.0e-5);
      BOOST_CHECK_CLOSE(std::real(responses[i].Get(j)),
                        std::real(kExpectedResponses[i].Get(j)), 1.0e-5);
      BOOST_CHECK_CLOSE(std::imag(responses[i].Get(j)),
                        std::imag(kExpectedResponses[i].Get(j)), 1.0e-5);
    }
  }
}

BOOST_FIXTURE_TEST_CASE(element_response_frequency_interpolation,
                        ResponseFixture) {
  const int element_id = 0;
  const double theta = M_PI / 6.0;  // 30 degrees
  const double phi = M_PI / 3.0;    // 60 degrees
  // Test at frequency between two available frequencies (should use closest)
  const double mid_frequency =
      (kExpectedFrequencies[0] + kExpectedFrequencies[1]) / 2.0;
  const aocommon::MC2x2 mid_response =
      feko_element_response.Response(element_id, mid_frequency, theta, phi);

  // Response should be valid and finite
  for (int i = 0; i < 4; ++i) {
    BOOST_CHECK(std::isfinite(std::real(mid_response.Get(i))));
    BOOST_CHECK(std::isfinite(std::imag(mid_response.Get(i))));
  }
}

BOOST_FIXTURE_TEST_CASE(element_response_symmetry, ResponseFixture) {
  const int element_id = 0;
  const double frequency = kExpectedFrequencies.front();
  const double theta = M_PI / 4.0;

  // Test response at phi and phi + pi (opposite directions)
  const aocommon::MC2x2 response1 =
      feko_element_response.Response(element_id, frequency, theta, 0.0);
  const aocommon::MC2x2 response2 =
      feko_element_response.Response(element_id, frequency, theta, M_PI);

  // Responses at opposite azimuths should generally be different
  // (unless the pattern is perfectly symmetric)
  // Just verify both are finite and valid
  for (int i = 0; i < 4; ++i) {
    BOOST_CHECK(std::isfinite(std::real(response1.Get(i))));
    BOOST_CHECK(std::isfinite(std::imag(response1.Get(i))));
    BOOST_CHECK(std::isfinite(std::real(response2.Get(i))));
    BOOST_CHECK(std::isfinite(std::imag(response2.Get(i))));
  }
}

BOOST_FIXTURE_TEST_CASE(element_response_requires_element_id, ResponseFixture) {
  const double frequency = kExpectedFrequencies.front();
  const double theta = M_PI / 4.0;
  const double phi = 0.0;

  // Calling Response without element_id should throw an exception
  BOOST_CHECK_THROW(feko_element_response.Response(frequency, theta, phi),
                    std::logic_error);
}

BOOST_FIXTURE_TEST_CASE(element_response_with_nonzero_element_id,
                        ResponseFixture) {
  const int element_id = 1;
  const double frequency = kExpectedFrequencies.front();
  const double theta = M_PI / 4.0;
  const double phi = 0.0;

  const aocommon::MC2x2 response =
      feko_element_response.Response(element_id, frequency, theta, phi);

  bool has_nonzero = false;
  for (int i = 0; i < 4; ++i) {
    if (std::abs(response.Get(i)) > 1.0e-10) {
      has_nonzero = true;
      break;
    }
  }
  BOOST_CHECK(has_nonzero);

  // The array overload should give the same result as the single call.
  const std::vector<aocommon::MC2x2> responses = feko_element_response.Response(
      element_id, frequency, std::span(&theta, 1), std::span(&phi, 1),
      std::span(&phi, 1));
  BOOST_REQUIRE_EQUAL(responses.size(), 1);
  for (int i = 0; i < 4; ++i) {
    BOOST_CHECK_EQUAL(responses[0].Get(i), response.Get(i));
  }
}

BOOST_FIXTURE_TEST_CASE(station_response_sums_all_element_responses,
                        ResponseFixture) {
  everybeam::Options options;
  options.element_response_model = everybeam::ElementResponseModel::kSkaLowFeko;
  options.coeff_path = SKA_LOW_FEKO_COEFF_PATH;

  casacore::MeasurementSet ms(OSKAR_MOCK_MS);
  std::unique_ptr<everybeam::telescope::Telescope> telescope =
      everybeam::Load(ms, options);

  const everybeam::telescope::PhasedArray& phased_array =
      dynamic_cast<const everybeam::telescope::PhasedArray&>(*telescope);
  const everybeam::Station& station = phased_array.GetStation(0);
  const everybeam::BeamFormer& beam_former =
      dynamic_cast<const everybeam::BeamFormer&>(station.GetAntenna());
  const std::size_t n_elements = beam_former.GetNrAntennas();
  BOOST_REQUIRE_GT(n_elements, 1);

  const everybeam::vector3r_t direction =
      beam_former.GetCoordinateSystem().axes.r;
  const double kFrequency = kExpectedFrequencies.front();
  const double kTime = 0.0;
  const everybeam::vector3r_t kNcp = {0.0, 0.0, 1.0};

  aocommon::MC2x2 response;
  station.Response(&response, kTime, std::span(&kFrequency, 1), direction,
                   std::span(&kFrequency, 1), direction, direction, false,
                   kNcp);

  // Transform the beam direction to the local coordinate system of the
  // elements, to obtain the direction that is passed to the element response.
  const everybeam::StationCoordinateSystem& coordinate_system =
      beam_former.GetCoordinateSystem();
  const everybeam::vector3r_t local_direction = {
      everybeam::dot(coordinate_system.axes.p, direction),
      everybeam::dot(coordinate_system.axes.q, direction),
      everybeam::dot(coordinate_system.axes.r, direction)};
  const everybeam::vector2r_t thetaphi =
      everybeam::cart2thetaphi(local_direction);

  const everybeam::ElementResponse& element_response =
      *station.GetElementResponse();
  aocommon::MC2x2 expected_response(0.0, 0.0, 0.0, 0.0);
  for (std::size_t i = 0; i < n_elements; ++i) {
    const everybeam::Element& element =
        dynamic_cast<const everybeam::Element&>(beam_former.GetAntenna(i));
    expected_response += element_response.Response(
        element.GetElementID(), kFrequency, thetaphi[0], thetaphi[1]);
  }
  expected_response =
      expected_response * (1.0 / static_cast<double>(n_elements));

  for (int i = 0; i < 4; ++i) {
    BOOST_CHECK_SMALL(std::abs(response.Get(i) - expected_response.Get(i)),
                      1.0e-9);
  }
}

BOOST_FIXTURE_TEST_CASE(station_tree_response_sums_all_element_responses,
                        ResponseFixture) {
  everybeam::StationNode antenna_node;
  antenna_node.AddChild({-1.0, 0.0, 0.0}, true, true);
  antenna_node.AddChild({1.0, 0.0, 0.0}, true, true);

  everybeam::StationNode station_tree;
  station_tree.AddChild(std::move(antenna_node), {0.0, 0.0, 0.0});

  everybeam::Options options;
  options.use_channel_frequency = true;
  options.element_response_model = everybeam::ElementResponseModel::kSkaLowFeko;
  options.coeff_path = SKA_LOW_FEKO_COEFF_PATH;

  const everybeam::telescope::OSKAR oskar(
      station_tree, everybeam::common::RaDecToDirection(0.75, -0.5), options);

  const everybeam::Station& station = oskar.GetStation(0);
  const everybeam::BeamFormer& beam_former =
      dynamic_cast<const everybeam::BeamFormer&>(station.GetAntenna());
  const std::size_t n_elements = beam_former.GetNrAntennas();
  BOOST_REQUIRE_EQUAL(n_elements, 2);

  const everybeam::vector3r_t direction = {0.0, 0.0, 1.0};
  const double kFrequency = kExpectedFrequencies.front();
  const double kTime = 0.0;
  const everybeam::vector3r_t kNcp = {0.0, 0.0, 1.0};

  aocommon::MC2x2 response;
  station.Response(&response, kTime, std::span(&kFrequency, 1), direction,
                   std::span(&kFrequency, 1), direction, direction, false,
                   kNcp);

  const everybeam::ElementResponse& element_response =
      *station.GetElementResponse();
  aocommon::MC2x2 expected_response(0.0, 0.0, 0.0, 0.0);
  for (std::size_t i = 0; i < n_elements; ++i) {
    const everybeam::Element& element =
        dynamic_cast<const everybeam::Element&>(beam_former.GetAntenna(i));
    BOOST_CHECK_EQUAL(element.GetElementID(), i);
    expected_response +=
        element_response.Response(element.GetElementID(), kFrequency, 0.0, 0.0);
  }
  expected_response =
      expected_response * (1.0 / static_cast<double>(n_elements));

  for (int i = 0; i < 4; ++i) {
    BOOST_CHECK_SMALL(std::abs(response.Get(i) - expected_response.Get(i)),
                      1.0e-9);
  }
}

BOOST_FIXTURE_TEST_CASE(element_response_edge_cases, ResponseFixture) {
  const int element_id = 0;
  const double frequency = kExpectedFrequencies.front();

  // Test at horizon (theta = pi/2)
  BOOST_CHECK_NO_THROW({
    const aocommon::MC2x2 response =
        feko_element_response.Response(element_id, frequency, M_PI / 2.0, 0.0);
    for (int i = 0; i < 4; ++i) {
      BOOST_CHECK(std::isfinite(std::real(response.Get(i))));
      BOOST_CHECK(std::isfinite(std::imag(response.Get(i))));
    }
  });

  // Test at zenith (theta = 0)
  BOOST_CHECK_NO_THROW({
    const aocommon::MC2x2 response =
        feko_element_response.Response(element_id, frequency, 0.0, 0.0);
    for (int i = 0; i < 4; ++i) {
      BOOST_CHECK(std::isfinite(std::real(response.Get(i))));
      BOOST_CHECK(std::isfinite(std::imag(response.Get(i))));
    }
  });

  {
    // Test with phi = 0 and phi = 2*pi (should give same result)
    const aocommon::MC2x2 response1 =
        feko_element_response.Response(element_id, frequency, M_PI / 4.0, 0.0);
    const aocommon::MC2x2 response2 = feko_element_response.Response(
        element_id, frequency, M_PI / 4.0, 2.0 * M_PI);

    // Should be approximately equal (within numerical precision)
    for (int i = 0; i < 4; ++i) {
      BOOST_CHECK_CLOSE(std::real(response1.Get(i)),
                        std::real(response2.Get(i)), 1.0e-6);
      BOOST_CHECK_CLOSE(std::imag(response1.Get(i)),
                        std::imag(response2.Get(i)), 1.0e-6);
    }
  }
}

BOOST_AUTO_TEST_CASE(load_oskar_with_feko_element_model) {
  using everybeam::ElementResponseModel;
  using everybeam::pointresponse::PointResponse;
  using everybeam::telescope::OSKAR;
  using everybeam::telescope::Telescope;

  everybeam::Options options;
  options.element_response_model = ElementResponseModel::kSkaLowFeko;
  options.coeff_path = SKA_LOW_FEKO_COEFF_PATH;

  casacore::MeasurementSet ms(OSKAR_MOCK_MS);

  // Load SKA Telescope
  std::unique_ptr<Telescope> telescope = Load(ms, options);

  // Assert if we indeed have an OSKAR pointer
  BOOST_CHECK(nullptr != dynamic_cast<OSKAR*>(telescope.get()));

  // Check that we can get a point response
  const double kTime = 4.45353e+09;
  std::unique_ptr<PointResponse> point_response =
      telescope->GetPointResponse(kTime);
  BOOST_CHECK(nullptr != point_response);
}

BOOST_AUTO_TEST_SUITE_END()
