// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "skamidpoint.h"
#include "../skamidbeam/skamidanalyticalresponse.h"

using everybeam::skamidbeam::SkaMidAnalyticalResponse;

namespace everybeam {
namespace pointresponse {

SkaMidPoint::SkaMidPoint(const telescope::SkaMid& ska_mid)
    : PointResponse(&ska_mid) {
  switch (ska_mid.GetOptions().element_response_model) {
    case ElementResponseModel::kSkaMidAnalytical:
      ska_mid_response_ = std::make_unique<SkaMidAnalyticalResponse>(
          ska_mid.GetDiameter(), ska_mid.GetBlockage());
      break;
    default:
      throw std::runtime_error(
          "Element response model not supported for SKA MID");
  }
}

void SkaMidPoint::Response([[maybe_unused]] BeamMode beam_mode,
                           std::complex<float>* buffer, double ra, double dec,
                           double freq, [[maybe_unused]] size_t station_idx,
                           size_t field_id) {
  const telescope::SkaMid& ska_mid_telescope =
      static_cast<const telescope::SkaMid&>(GetTelescope());

  double pdir_ra;
  double pdir_dec;
  std::tie(pdir_ra, pdir_dec) = ska_mid_telescope.GetFieldPointing()[field_id];
  ska_mid_response_->Render(buffer, ra, dec, pdir_ra, pdir_dec, freq);
}

}  // namespace pointresponse
}  // namespace everybeam
