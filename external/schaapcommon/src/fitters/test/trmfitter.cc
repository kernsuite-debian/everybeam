
// SPDX-License-Identifier: LGPL-3.0-only

#include <boost/test/unit_test.hpp>

#include "fitters/rmfitter.h"

#include <aocommon/uvector.h>

#include <random>

namespace schaapcommon::fitters {
namespace {

constexpr size_t kNChannels = 200;

inline std::vector<double> LofarFrequencies() {
  std::vector<double> frequencies;
  for (size_t i = 0; i != kNChannels; ++i) {
    // 120 - 160 MHz
    frequencies.push_back(double(i) * 0.2e6 + 120e6);
  }
  return frequencies;
}

inline std::vector<double> LofarHighResFrequencies(size_t oversampling) {
  std::vector<double> frequencies;
  for (size_t i = 0; i != kNChannels * oversampling; ++i) {
    // 120 - 160 MHz
    frequencies.push_back((double(i) - 0.5) * (0.2e6 / oversampling) + 120e6);
  }
  return frequencies;
}

inline std::vector<double> LofarChannelWidths() { return std::vector<double>(kNChannels, 0.2e6); }

inline std::vector<float> GetNonUniformWeights() {
  std::vector<float> weights;
  for (size_t channel = 0; channel != kNChannels; ++channel) {
    weights.emplace_back(channel % 3 == 0 ? 2.0 : 3.0);
  }
  return weights;
}

inline void AddTestRmSignal(std::span<float> data, double rm, double magnitude,
                            size_t oversampling) {
  const std::vector<double> frequencies = LofarHighResFrequencies(oversampling);
  const std::vector<double> wavelengths = rm::MakeWavelengthSquaredVector(frequencies);
  const size_t n_channels = frequencies.size() / oversampling;
  for (size_t channel = 0; channel != n_channels; ++channel) {
    std::complex<double> sum = 0.0;
    for (size_t k = 0; k != oversampling; ++k) {
      const double w = wavelengths[channel * oversampling + k];
      const double theta = 2.0 * w * rm;
      sum += std::polar(magnitude, theta);
    }
    const std::complex<float> value = std::complex<float>(sum / static_cast<double>(oversampling));
    data[channel * 2] += value.real();
    data[channel * 2 + 1] += value.imag();
  }
}

inline void TestRm0(const RmFitter& fitter, double magnitude) {
  // Test an RM 0 signal
  std::vector<float> data;
  const std::vector<double> frequencies = LofarFrequencies();
  for (size_t i = 0; i != frequencies.size(); ++i) {
    data.emplace_back(magnitude);
    data.emplace_back(0.0);
  }
  const auto [result_rm, result_magnitude] = fitter.FindPeakRm(data);
  BOOST_CHECK_LT(std::abs(result_rm), 0.1);
  BOOST_CHECK_GT(result_magnitude, magnitude - 0.1);
  BOOST_CHECK_LT(result_magnitude, magnitude + 0.1);
}

inline void CheckCloseAbsTolerance(double value, double expected, double absolute_tolerance) {
  BOOST_CHECK_GT(value, expected - absolute_tolerance);
  BOOST_CHECK_LT(value, expected + absolute_tolerance);
}

}  // namespace

BOOST_AUTO_TEST_SUITE(rm_fitter)

BOOST_AUTO_TEST_CASE(conversion) {
  BOOST_CHECK_CLOSE_FRACTION(1.0, rm::FrequencyToWavelengthSquared(299.8e6), 1e-3);
  BOOST_CHECK_CLOSE_FRACTION(16.4126, rm::FrequencyToWavelengthSquared(74e6), 1e-3);
}

BOOST_AUTO_TEST_CASE(grid_parameters) {
  const std::vector<double> frequencies = LofarFrequencies();
  const std::vector<double> wavelengths = rm::MakeWavelengthSquaredVector(frequencies);
  const std::pair<size_t, float> result = rm::GetPhiGridParameters(wavelengths);
  // Current implementation return 3876, but any reasonable value is okay:
  BOOST_CHECK_GT(result.first, 2000);
  BOOST_CHECK_LT(result.first, 5000);
  // Similarly, implementation return 355.928589, but any reasonable value is
  // okay:
  BOOST_CHECK_GT(result.second, 250);
  BOOST_CHECK_LT(result.second, 600);
}

BOOST_AUTO_TEST_CASE(single_channel) {
  const std::vector<double> frequencies = LofarFrequencies();
  const double frequency = 120e6;
  const float weight = 1.0;
  const RmFitter fitter(std::span(&frequency, 1), std::span(&weight, 1));
}

BOOST_AUTO_TEST_CASE(find_peak_rm_and_fit) {
  const std::vector<double> frequencies = LofarFrequencies();
  const std::vector<double> wavelengths = rm::MakeWavelengthSquaredVector(frequencies);
  const RmFitter fitter(frequencies, GetNonUniformWeights());
  // Construct an array with two signals with different Faraday depths and
  // brightnesses.
  std::vector<float> data(frequencies.size() * 2, 0.0f);
  const float magnitude_a = 25.0;
  const float rm_a = 8.0;
  const float magnitude_b = 10.0;
  const float rm_b = 3.0;
  constexpr size_t kOversampling = 1;
  AddTestRmSignal(data, rm_a, magnitude_a, kOversampling);
  AddTestRmSignal(data, rm_b, magnitude_b, kOversampling);
  float result_rm;
  float result_magnitude;
  // FindPeakRm should find the strongest signal
  std::tie(result_rm, result_magnitude) = fitter.FindPeakRm(data);
  CheckCloseAbsTolerance(result_rm, rm_a, 0.1);
  CheckCloseAbsTolerance(result_magnitude, magnitude_a, 0.5);

  // Fitting the data should replace the data with data from the
  // strongest signal.
  std::vector<float> fitted_data = data;
  fitter.Fit(fitted_data);

  // A first simple test if fitting worked: the new data should still
  // have the strongest signal
  std::tie(result_rm, result_magnitude) = fitter.FindPeakRm(fitted_data);
  CheckCloseAbsTolerance(result_rm, rm_a, 0.1);
  CheckCloseAbsTolerance(result_magnitude, magnitude_a, 0.5);

  // Now subtract the fitted data with the strongest signal from the
  // original data with two signals. The result should be that the
  // weaker signal is left.
  for (size_t i = 0; i != data.size(); ++i) {
    data[i] -= fitted_data[i];
  }
  std::tie(result_rm, result_magnitude) = fitter.FindPeakRm(data);
  CheckCloseAbsTolerance(result_rm, rm_b, 0.1);
  CheckCloseAbsTolerance(result_magnitude, magnitude_b, 0.5);
}

BOOST_AUTO_TEST_CASE(rm_0_without_depolarization) {
  const std::vector<double> frequencies = LofarFrequencies();
  const RmFitter fitter(frequencies, std::vector<float>(frequencies.size(), 7.0f));
  TestRm0(fitter, 19.82);
}

BOOST_AUTO_TEST_CASE(find_peak_rm_and_fit_with_depolarisation) {
  const size_t kOversampling = 20;
  const std::vector<double> hires_frequencies = LofarHighResFrequencies(kOversampling);
  const std::vector<double> frequencies = LofarFrequencies();
  const std::vector<double> hires_wavelengths = rm::MakeWavelengthSquaredVector(hires_frequencies);
  const std::vector<float> weights = GetNonUniformWeights();
  const RmFitter corrected_fitter(frequencies, weights, LofarChannelWidths());
  const RmFitter uncorrected_fitter(frequencies, weights);
  // Construct an array with two signals with different Faraday depths and
  // brightnesses. Evaluate it at 20x higher resolution and average to include
  // channel depolarisation.
  std::vector<float> data(frequencies.size() * 2);
  constexpr float kMagnitudeA = 24.0;
  // This is chosen to lie exactly on the sampled RM grid.
  constexpr float kRmA = 19.9268646;
  constexpr float kMagnitudeB = 10.0;
  constexpr float kRmB = 3.0;
  AddTestRmSignal(data, kRmA, kMagnitudeA, kOversampling);
  AddTestRmSignal(data, kRmB, kMagnitudeB, kOversampling);
  float result_rm;
  float result_magnitude;
  // FindPeakRm should find the strongest signal
  std::tie(result_rm, result_magnitude) = corrected_fitter.FindPeakRm(data);
  const float uncorrected = uncorrected_fitter.FindPeakRm(data).second;
  CheckCloseAbsTolerance(result_rm, kRmA, 0.01);
  CheckCloseAbsTolerance(result_magnitude, kMagnitudeA, 0.5);
  BOOST_CHECK_GT(result_magnitude, uncorrected);
  BOOST_CHECK_CLOSE_FRACTION(uncorrected / result_magnitude, 0.986843884f, 1e-3f);

  // Fitting the data should replace the data with data from the
  // strongest signal.
  std::vector<float> fitted_data = data;
  corrected_fitter.Fit(fitted_data);

  // A first simple test if fitting worked: the new data should still
  // have the strongest signal
  std::tie(result_rm, result_magnitude) = corrected_fitter.FindPeakRm(fitted_data);
  CheckCloseAbsTolerance(result_rm, kRmA, 0.01);
  CheckCloseAbsTolerance(result_magnitude, kMagnitudeA, 0.5);

  // Now subtract the fitted data with the strongest signal from the
  // original data with two signals. The result should be that the
  // weaker signal is left.
  for (size_t i = 0; i != data.size(); ++i) {
    data[i] -= fitted_data[i];
  }
  std::tie(result_rm, result_magnitude) = corrected_fitter.FindPeakRm(data);
  CheckCloseAbsTolerance(result_rm, kRmB, 0.1);
  CheckCloseAbsTolerance(result_magnitude, kMagnitudeB, 0.5);
}

BOOST_AUTO_TEST_CASE(rm_0_with_depolarization) {
  const std::vector<double> frequencies = LofarFrequencies();
  const RmFitter fitter(frequencies, GetNonUniformWeights(), LofarChannelWidths());
  TestRm0(fitter, 13.21);
}

BOOST_AUTO_TEST_CASE(transform_to_phi) {
  const std::vector<double> frequencies = LofarFrequencies();
  const std::vector<float> weights(frequencies.size(), 1.0f);
  const RmFitter fitter(frequencies, weights);

  const size_t phi_index = fitter.GetNPhi() / 3;
  const std::complex<float> expected_value(3.2f, -1.7f);

  // Create a frequency-domain signal for one RM component.
  std::vector<float> data(frequencies.size() * 2);
  fitter.EvaluateRm(data, phi_index, expected_value);

  const std::complex<float>* complex_data = reinterpret_cast<std::complex<float>*>(data.data());
  const std::span<const std::complex<float>> frequency_data(complex_data, frequencies.size());

  std::vector<std::complex<float>> phi_data(fitter.GetNPhi());
  fitter.TransformToPhi(frequency_data, phi_data);

  // The injected RM should be the strongest component.
  const auto max_iterator = std::max_element(
      phi_data.begin(), phi_data.end(),
      [](std::complex<float> a, std::complex<float> b) { return std::norm(a) < std::norm(b); });

  const size_t found_index = max_iterator - phi_data.begin();

  BOOST_CHECK_EQUAL(found_index, phi_index);
  BOOST_CHECK_CLOSE_FRACTION(std::abs(*max_iterator), std::abs(expected_value), 1e-3);
  BOOST_CHECK_CLOSE_FRACTION(max_iterator->real(), expected_value.real(), 1e-3);
  BOOST_CHECK_CLOSE_FRACTION(max_iterator->imag(), expected_value.imag(), 1e-3);
}

BOOST_AUTO_TEST_CASE(transform_to_frequency) {
  const std::vector<double> frequencies = LofarFrequencies();
  const std::vector<float> weights(frequencies.size(), 1.0f);
  const RmFitter fitter(frequencies, weights);

  const size_t phi_index = fitter.GetNPhi() / 2 + 10;
  const std::complex<float> expected_value(-2.4f, 4.1f);

  // Create a sparse RM spectrum.
  std::vector<std::complex<float>> phi_data(fitter.GetNPhi());
  phi_data[phi_index] = expected_value;

  // Transform back to frequency space.
  std::vector<std::complex<float>> frequency_data(frequencies.size(), 0.0f);
  fitter.TransformToFrequency(phi_data, frequency_data);

  // Generate the expected frequency-domain signal.
  std::vector<float> expected_float(frequencies.size() * 2);
  fitter.EvaluateRm(expected_float, phi_index, expected_value);

  for (size_t i = 0; i != frequencies.size(); ++i) {
    const std::complex<float> expected(expected_float[2 * i], expected_float[2 * i + 1]);

    BOOST_CHECK_CLOSE_FRACTION(frequency_data[i].real(), expected.real(), 1e-3);
    BOOST_CHECK_CLOSE_FRACTION(frequency_data[i].imag(), expected.imag(), 1e-3);
  }
}

BOOST_AUTO_TEST_SUITE_END()
}  // namespace schaapcommon::fitters
