// skamidgrid.h: Class for computing the circular symmetric (gridded) response.
//
// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_GRIDDEDRESPONSE_SKAMIDGRID_H_
#define EVERYBEAM_GRIDDEDRESPONSE_SKAMIDGRID_H_

#include "dishgrid.h"
#include "../elementresponse.h"
#include "../skamidbeam/skamidresponse.h"
#include "../telescope/skamid.h"

namespace everybeam {
namespace griddedresponse {

class SkaMidGrid final : public DishGrid {
 public:
  SkaMidGrid(const telescope::SkaMid& ska_mid,
             const aocommon::CoordinateSystem coordinate_system);

  void Response(BeamMode beam_mode, std::complex<float>* buffer, double time,
                double frequency, size_t station_idx, size_t field_id) override;

 private:
  std::unique_ptr<everybeam::skamidbeam::SkaMidResponse> ska_mid_response_;
};
}  // namespace griddedresponse
}  // namespace everybeam
#endif  // EVERYBEAM_GRIDDEDRESPONSE_SKAMIDGRID_H_
