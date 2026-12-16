#ifndef RADLER_MATH_RM_FITTER_H_
#define RADLER_MATH_RM_FITTER_H_

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <numeric>
#include <span>
#include <vector>

namespace schaapcommon::fitters {
namespace rm {

/**
 * Convert a frequency in Hz into a wavelength squared number
 * in meter^2.
 */
inline double FrequencyToWavelengthSquared(double frequency) {
  const double wavelength = 299792458.0 / frequency;
  return wavelength * wavelength;
}

/**
 * Get the phase factor corresponding to a given Faraday depth (phi) and
 * wavelength squared value (in m^2).
 *
 * The returned factor's phase is opposite to the observed phase such that
 * they can be multiplied together to de-rotate the signal.
 */
inline std::complex<float> GetPhaseFactor(double phi, double wavelength_squared) {
  const double phase = 2.0 * phi * wavelength_squared;
  return {static_cast<float>(std::cos(phase)), static_cast<float>(std::sin(phase))};
}

/**
 * Convert an array of frequencies in Hz to a vector of wavelength-squared
 * values in meter^2.
 */
inline std::vector<double> MakeWavelengthSquaredVector(std::span<const double> frequencies) {
  std::vector<double> wavelength_squared_;
  wavelength_squared_.reserve(frequencies.size());
  for (double f : frequencies) {
    wavelength_squared_.emplace_back(FrequencyToWavelengthSquared(f));
  }
  return wavelength_squared_;
}

/**
 * Determine appropriate values for the Faraday depth grid. The returned value
 * consists of the number of grid points n and the maximum Faraday depth p_max.
 * The Faraday depth of a grid point at index i can then be calculated using:
 *   p_max * (i / n) - p_max / 2.
 * @returns a pair where first is the number of grid points and second is the
 * maximum Faraday depth.
 */
inline std::pair<size_t, double> GetPhiGridParameters(std::span<const double> wavelength_squared) {
  double max_phi;
  size_t n_phi;
  if (wavelength_squared.size() > 1) {
    double max_distance = wavelength_squared.front() - wavelength_squared.back();
    assert(max_distance > 0);
    double min_distance = std::numeric_limits<double>::max();
    for (size_t i = 0; i + 1 != wavelength_squared.size(); ++i) {
      const double delta = wavelength_squared[i] - wavelength_squared[i + 1];
      assert(delta > 0);
      min_distance = std::min(delta, min_distance);
    }
    // The max frequency is 1 / min_distance. A frequency 'turn' is 2 pi, but
    // the phi-to-phase factor is 2 (without pi). Hence the factor of pi.
    max_phi = M_PI / min_distance;
    // (1/min_distance) / (1/max_distance)
    // = phi_range_ * max_distance
    // The factor 4 is to oversample the phi grid, so that the maximum phi
    // value can be more accurately measured.
    n_phi = std::ceil(4.0 * max_distance * max_phi);

    // Prefer the grid to have an even size, so that rm 0 is
    // exactly on a grid point.
    if (n_phi % 2 != 0) ++n_phi;
  } else {
    max_phi = 0.0;
    n_phi = 1;
  }
  return {n_phi, max_phi};
}

/**
 * Compute the average phase factor over a frequency channel.
 * This accounts for bandwidth depolarization.
 */
inline std::complex<float> GetChannelAveragePhaseFactor(double phi, double centre_frequency,
                                                        double bandwidth) {
  assert(centre_frequency > bandwidth / 2.0);
  if (bandwidth == 0.0) {
    // Fallback to centre frequency
    const double lambda2 = FrequencyToWavelengthSquared(centre_frequency);
    return GetPhaseFactor(phi, lambda2);
  }

  // Simple numerical integration over 25 points. 25 is a bit arbitrary, but sufficient
  // for the use case. If the RM is so high that the correction is not accurate enough,
  // the synthesis will be inaccurate anyway.
  constexpr size_t kNPoints = 25;
  constexpr double kOverNPoints = 1.0 / kNPoints;
  std::complex<double> sum{0.0, 0.0};

  const double df = bandwidth * kOverNPoints;
  for (size_t k = 0; k != kNPoints; ++k) {
    const double f = centre_frequency - bandwidth / 2.0 + (k + 0.5) * df;
    const double lambda2 = FrequencyToWavelengthSquared(f);
    sum += GetPhaseFactor(phi, lambda2);
  }
  return static_cast<std::complex<float>>(sum * kOverNPoints);
}

}  // namespace rm

/**
 * Class that can perform rotation measure fitting. It's interface is tailored
 * for usage inside the spectral fitting of clean.
 */
class RmFitter {
 public:
  /**
   * Construct a fitter from an array of frequency values in Hz. The frequencies
   * are used to determine an appropriate Faraday depth grid. The frequencies
   * should be specified in strictly ascending order.
   *
   * When this constructor is used, no channel depolarization is calculated in
   * any of the functions.
   */
  RmFitter(std::span<const double> frequencies, std::span<const float> weights)
      : weights_(weights.begin(), weights.end()) {
    Initialize(frequencies);
    normalization_factors_.assign(n_phi_, 1.0f / sum_of_weights_);
    phasors_ = MakePhasorsMatrix();
    inverse_phasors_.resize(phasors_.size());
    for (size_t i = 0; i != phasors_.size(); ++i) inverse_phasors_[i] = std::conj(phasors_[i]);
    ApplyWeights(inverse_phasors_);
  }

  /**
   * Construct a fitter from an array of frequency values in Hz and apply channel depolarization
   * corrections. The frequencies are used to determine an appropriate Faraday depth grid.
   * The frequencies should be specified in strictly ascending order.
   */
  RmFitter(std::span<const double> frequencies, std::span<const float> weights,
           std::span<const double> channel_widths)
      : weights_(weights.begin(), weights.end()) {
    assert(frequencies.size() == channel_widths.size());
    for ([[maybe_unused]] double width : channel_widths) {
      assert(width >= 0.0);
    }
    Initialize(frequencies);
    phasors_.resize(frequencies.size() * n_phi_);
    normalization_factors_.resize(n_phi_);
    MakePhasorsMatrixWithDepolarization(phasors_, normalization_factors_, frequencies,
                                        channel_widths);
    inverse_phasors_.resize(phasors_.size());
    for (size_t i = 0; i != phasors_.size(); ++i) inverse_phasors_[i] = std::conj(phasors_[i]);
    ApplyWeights(inverse_phasors_);
  }

  /**
   * Finds the strongest signal in the data, and replaces the data with only
   * that signal. The data array is an array of real and imaginary values.
   * It should have a total of '2 x n_frequencies' values. The data has type
   * float instead of complex to match with how the data is stored in the
   * deconvolution procedures.
   *
   * When channel depolarization has been enabled, the RM signal that data is replaced with,
   * includes channel depolarization, such that subtraction of this value from the original data
   * removes the contribution of the signal at the found RM.
   */
  void Fit(std::span<float> data) const {
    const std::pair<size_t, std::complex<float>> value = FindPeakRmIndex(data);
    EvaluateRm(data, value.first, value.second);
  }

  /**
   * Function that returns the Faraday depth and magnitude of the strongest
   * signal. The magnitude will be corrected for channel depolarization if
   * that is enabled.
   * See @ref Fit() for the structure of @p data.
   */
  std::pair<float, float> FindPeakRm(std::span<const float> data) const {
    const std::pair<size_t, std::complex<float>> value = FindPeakRmIndex(data);
    const float amplitude = std::abs(value.second);
    return {GetPhi(value.first), amplitude};
  }

  /**
   * Get the rotation measure phi angle for a rm grid index.
   */
  float GetPhi(size_t grid_index) const {
    return phi_range_ * grid_index / n_phi_ - phi_range_ * 0.5;
  }

  size_t GetNPhi() const { return n_phi_; }
  size_t GetNChannels() const { return wavelength_squared_.size(); }

  /**
   * Fill the data with a simulated rotation measure signal.
   * @param data Span of n_channels x 2 values that will be filled with the signal.
   * @param phi_index The grid index of the RM value to simulate.
   * @param rm_value The RM value to simulate (amplitude and phase).
   */
  void EvaluateRm(std::span<float> data, size_t phi_index, std::complex<float> rm_value) const {
    std::vector<std::complex<float>>::const_iterator phasor =
        phasors_.begin() + phi_index * wavelength_squared_.size();
    for (size_t j = 0; j != wavelength_squared_.size(); ++j) {
      const std::complex<float> value = *phasor * rm_value;
      data[j * 2] = value.real();
      data[j * 2 + 1] = value.imag();
      ++phasor;
    }
  }

  /**
   * Transforms a spectrum from frequency domain to Faraday
   * rotation measure domain.
   * @param input Should be of size n_channels, and holds the Q and U
   * stored together as complex value.
   * @param output Should be of size n_phi. Will be used to store the
   * RM-domain values.
   */
  void TransformToPhi(std::span<const std::complex<float>> input,
                      std::span<std::complex<float>> output) const {
    assert(input.size() == wavelength_squared_.size());
    assert(output.size() == n_phi_);

    PartiallyTransformToPhi(input, output, 0);
  }

  /**
   * Same as @ref TransformToPhi(), except it calculates only a specific range of
   * phi values. The range starts at @p start_phi_index and the size of the range
   * is given by the size of @p output. The sum of the two may not be larger than
   * @ref GetNPhi().
   */
  void PartiallyTransformToPhi(std::span<const std::complex<float>> input,
                               std::span<std::complex<float>> output,
                               size_t start_phi_index) const {
    const size_t n_channels = wavelength_squared_.size();
    assert(input.size() == n_channels);
    size_t end_phi_index = start_phi_index + output.size();
    assert(end_phi_index <= n_phi_);
    std::complex<float>* output_ptr = output.data();

    for (size_t phi_index = start_phi_index; phi_index != end_phi_index; ++phi_index) {
      std::vector<std::complex<float>>::const_iterator inverse_phasor =
          inverse_phasors_.begin() + phi_index * n_channels;
      std::complex<float> sum = 0.0f;
      for (size_t channel = 0; channel != n_channels; ++channel) {
        const std::complex<float> value = input[channel];
        if (weights_[channel] != 0.0) {
          sum += value * *inverse_phasor;
        }
        ++inverse_phasor;
      }
      *output_ptr = sum * normalization_factors_[phi_index];
      ++output_ptr;
    }
  }

  /**
   * Transformation of RM domain to frequency domain. Therefore the
   * counterpart of @ref TransformToPhi().
   *
   * It will not entirely be reciprocal if the signal was not sparse, as
   * the back and forward transformations lose some information.
   *
   * @param input Should be of size n_phi_, and holds the RM-domain values.
   * @param output Should be of size n_channels. Will be used to store the
   * Q and U stored together as complex value.
   */
  void TransformToFrequency(std::span<const std::complex<float>> input,
                            std::span<std::complex<float>> output) const {
    const size_t n_channels = wavelength_squared_.size();
    assert(input.size() == n_phi_);
    assert(output.size() == n_channels);

    std::fill(output.begin(), output.end(), 0.0f);
    for (size_t phi_index = 0; phi_index != input.size(); ++phi_index) {
      const std::complex<float> value = input[phi_index];
      std::vector<std::complex<float>>::const_iterator phasor =
          phasors_.begin() + phi_index * n_channels;
      for (size_t channel = 0; channel != n_channels; ++channel) {
        output[channel] += value * *phasor;
        ++phasor;
      }
    }
  }

 private:
  void Initialize(std::span<const double> frequencies) {
    sum_of_weights_ = std::accumulate(weights_.begin(), weights_.end(), 0.0f);
    assert(weights_.size() == frequencies.size());
    wavelength_squared_ = rm::MakeWavelengthSquaredVector(frequencies);
    std::tie(n_phi_, phi_range_) = rm::GetPhiGridParameters(wavelength_squared_);
  }

  /**
   * Returns the grid index of the RM value with the largest norm, together with
   * the amplitude of that RM value. The amplitude will be corrected for
   * channel depolarization if enabled.
   */
  std::pair<size_t, std::complex<float>> FindPeakRmIndex(std::span<const float> data) const {
    assert(data.size() == wavelength_squared_.size() * 2);
    std::vector<std::complex<float>>::const_iterator inverse_phasor = inverse_phasors_.begin();

    size_t peak_index = 0;
    std::complex<float> peak_value = 0.0;
    float peak_value_norm = 0.0f;
    for (size_t i = 0; i != n_phi_; ++i) {
      std::complex<float> rm_value = 0.0f;
      for (size_t j = 0; j != wavelength_squared_.size(); ++j) {
        const std::complex<float> value(data[j * 2], data[j * 2 + 1]);
        if (weights_[j] != 0.0) rm_value += value * *inverse_phasor;
        ++inverse_phasor;
      }
      const float rm_value_norm = std::norm(rm_value);
      if (i == 0 || rm_value_norm > peak_value_norm) {
        peak_index = i;
        peak_value = rm_value;
        peak_value_norm = rm_value_norm;
      }
    }

    const std::complex<float> value = peak_value * normalization_factors_[peak_index];
    return {peak_index, value};
  }

  std::vector<std::complex<float>> MakePhasorsMatrix() const {
    std::vector<std::complex<float>> phasors;
    phasors.reserve(n_phi_ * wavelength_squared_.size());
    for (size_t phi_index = 0; phi_index != n_phi_; ++phi_index) {
      const double phi = GetPhi(phi_index);
      for (size_t channel = 0; channel != wavelength_squared_.size(); ++channel) {
        const double w = wavelength_squared_[channel];
        phasors.push_back(rm::GetPhaseFactor(phi, w));
      }
    }
    return phasors;
  }

  void MakePhasorsMatrixWithDepolarization(std::span<std::complex<float>> phasors,
                                           std::span<float> normalization_factors,
                                           std::span<const double> frequencies,
                                           std::span<const double> channel_widths) const {
    assert(phasors.size() == frequencies.size() * n_phi_);
    assert(normalization_factors.size() == n_phi_);
    assert(channel_widths.size() == frequencies.size());
    for (size_t phi_index = 0; phi_index != n_phi_; ++phi_index) {
      double normalization_factor = 0.0;
      const double phi = GetPhi(phi_index);
      std::complex<float>* phi_phasors = &phasors[phi_index * wavelength_squared_.size()];
      for (size_t ch = 0; ch != wavelength_squared_.size(); ++ch) {
        const std::complex<float> value =
            rm::GetChannelAveragePhaseFactor(phi, frequencies[ch], channel_widths[ch]);
        normalization_factor += std::norm(value) * weights_[ch];
        phi_phasors[ch] = value;
      }
      normalization_factors[phi_index] = 1.0 / normalization_factor;
    }
  }

  void ApplyWeights(std::span<std::complex<float>> phasors) const {
    assert(phasors.size() == wavelength_squared_.size() * n_phi_);
    for (size_t phi_index = 0; phi_index != n_phi_; ++phi_index) {
      std::complex<float>* phi_phasors = &phasors[phi_index * wavelength_squared_.size()];
      for (size_t ch = 0; ch != wavelength_squared_.size(); ++ch) {
        phi_phasors[ch] *= weights_[ch];
      }
    }
  }

  size_t n_phi_;
  double phi_range_;
  // Wavelength² of each channel.
  std::vector<double> wavelength_squared_;
  // Weights for each channel.
  std::vector<float> weights_;
  // Sum over weights_.
  float sum_of_weights_;
  // Forward transformation matrix of n_channels x n_phi, optionally including depolarization
  // corrections.
  std::vector<std::complex<float>> phasors_;
  // Backward transformation matrix of n_channels x n_phi. It is the conjugate of phasors, but
  // pre-multiplied by the weights, since this matrix is used to go from observation
  // domain to rm domain.
  std::vector<std::complex<float>> inverse_phasors_;
  // Vector to correct the loss caused by depolarization for a given phi index, as well as
  // correction for the weights. Only used for the backward direction transformations.
  std::vector<float> normalization_factors_;
};

}  // namespace schaapcommon::fitters

#endif
