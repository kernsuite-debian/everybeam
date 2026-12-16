// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_EEP_GRID_ELEMENT_RESPONSE_H_
#define EVERYBEAM_EEP_GRID_ELEMENT_RESPONSE_H_

#include "../eep/eepgrid.h"
#include "../elementresponse.h"

namespace everybeam {

/**
 * The EepGridElementResponse class is a tiny wrapper around the EepGrid
 * class, which implements the ElementResponse interface.
 */
class EVERYBEAM_VISIBLE EepGridElementResponse : public ElementResponse {
 public:
  /** Constructor. Loads the EEP grid from the given file. */
  EepGridElementResponse(const std::string& filename) : grid_(filename) {}

  ElementResponseModel GetModel() const override {
    return ElementResponseModel::kGriddedEep;
  }

  aocommon::MC2x2 Response(double freq, double theta,
                           double phi) const override {
    return grid_.Interpolate(phi, theta, freq);
  }

 private:
  EepGrid grid_;
};

}  // namespace everybeam
#endif  // EVERYBEAM_EEP_GRID_ELEMENT_RESPONSE_H_
