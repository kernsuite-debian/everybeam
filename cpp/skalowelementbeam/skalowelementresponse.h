// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef SKA_LOW_ELEMENT_RESPONSE_H_
#define SKA_LOW_ELEMENT_RESPONSE_H_

#include <map>
#include <memory>
#include <mutex>
#include <span>

#include "skalowfekocoefficients.h"

#include "../elementresponse.h"

extern "C" {
// Using this forward declaration allows PRIVATE linking to ska-sdp-func.
struct sdp_Mem;
}

namespace everybeam {

/// Implementation of the FEKO element response model
/// This class is the core of the public API of the skalowelementbeam library.
class EVERYBEAM_PUBLIC_API SkaLowFekoElementResponse : public ElementResponse {
 public:
  using CoefficientsMap =
      std::map<float, std::unique_ptr<SkaLowFekoCoefficients>>;

  /** Constructor loading the default coefficients file */
  SkaLowFekoElementResponse() {}

  /** Put the destructor in the .cc file, since Reusables is defined there. */
  ~SkaLowFekoElementResponse() override;

  SkaLowFekoElementResponse(const SkaLowFekoElementResponse&) = delete;
  SkaLowFekoElementResponse& operator=(const SkaLowFekoElementResponse&) =
      delete;

  /**
   * Constructor loading a custom coefficients file
   * @param path Path containg the FEKO coefficient files
   */
  SkaLowFekoElementResponse(const std::string& path, size_t l_max = 0);

  ElementResponseModel GetModel() const final override {
    return ElementResponseModel::kSkaLowFeko;
  }

  std::vector<aocommon::MC2x2> Response(int element_id, double frequency,
                                        std::span<const double> thetas,
                                        std::span<const double> phis_x,
                                        std::span<const double> phis_y) const;

  aocommon::MC2x2 Response(double freq, double theta,
                           double phi) const final override {
    // This ElementResponse model is element specific
    throw std::logic_error(
        "SkaLowFekoElementResponse: missing argument element_id");
  }

  aocommon::MC2x2 Response(int element_id, double freq, double theta,
                           double phi) const final override;

  /// Provides access to the loaded coefficients, for testing purposes.
  static const CoefficientsMap& GetCoefficientsMap() {
    return coefficients_map_;
  }

  /**
   * Determines the coefficients closest to the requested frequency.
   * @note Making this function const instead of static ensures that it's always
   * called after initialising the coefficients map, which happens in the first
   * constructor call.
   * @return Reference to closest coefficients.
   */
  const SkaLowFekoCoefficients& FindClosestCoefficients(double frequency) const;

 private:
  static void UpdateCoefficientsMap(const std::string& path);

  static std::filesystem::path coefficients_path_;
  static CoefficientsMap coefficients_map_;
  // Protects access to coefficients_path_ and coefficients_map_.
  static std::mutex mutex_;

  size_t l_max_ = -1;

  /// Reusable square root values for sdp_element_beam_spherical_wave_feko.
  sdp_Mem* root_n_ = nullptr;
};
}  // namespace everybeam
#endif  // SKA_LOW_ELEMENT_RESPONSE_H_
