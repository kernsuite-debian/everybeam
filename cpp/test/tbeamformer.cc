// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "../beamformer.h"
#include "../element.h"
#include "../elementresponse.h"

#include <boost/test/unit_test.hpp>

namespace {

using everybeam::ElementResponse;
using everybeam::ElementResponseModel;

/// Counts how often the element response is evaluated.
class ElementResponseCounter final : public ElementResponse {
 public:
  ElementResponseModel GetModel() const override {
    return ElementResponseModel::kHamaker;
  }

  aocommon::MC2x2 Response(double freq, double theta,
                           double phi) const override {
    return Response(0, freq, theta, phi);
  }

  aocommon::MC2x2 Response(int element_id, double freq, double theta,
                           double phi) const override {
    ++call_count_;
    return aocommon::MC2x2::Unity();
  }

  std::size_t CallCount() const { return call_count_; }

 private:
  mutable std::size_t call_count_ = 0;
};

}  // namespace

BOOST_AUTO_TEST_SUITE(tbeamformer)

BOOST_AUTO_TEST_CASE(fully_disabled_elements_are_skipped) {
  const everybeam::StationCoordinateSystem coordinate_system;

  auto beam_former = std::make_shared<everybeam::BeamFormer>(coordinate_system);
  // Element 0: enabled in both polarizations.
  // Element 1: disabled in both polarizations, so its response must be skipped.
  // Element 2: enabled in X only, so it must still be evaluated.
  beam_former->AddAntenna(
      std::make_shared<everybeam::Element>(coordinate_system, 0));
  beam_former->AddAntenna(
      std::make_shared<everybeam::Element>(coordinate_system, 1, false, false));
  beam_former->AddAntenna(
      std::make_shared<everybeam::Element>(coordinate_system, 2, true, false));

  ElementResponseCounter element_response;

  const std::vector<double> freqs = {100.0e6};
  const everybeam::vector3r_t direction = {0.0, 0.0, 1.0};

  everybeam::Antenna::Options options;
  options.reference_freqs = freqs;
  options.station0 = direction;
  options.tile0 = direction;
  options.rotate = false;

  aocommon::MC2x2 result;
  constexpr double kTime = 0.0;
  beam_former->Response(&result, element_response, kTime, freqs, direction,
                        options);

  // Only elements 0 and 2 may be evaluated; element 1 is fully disabled.
  BOOST_CHECK_EQUAL(element_response.CallCount(), 2);
}

BOOST_AUTO_TEST_SUITE_END()
