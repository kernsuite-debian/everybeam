// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_MULTISTATIONRESPONSE_H_
#define EVERYBEAM_MULTISTATIONRESPONSE_H_

#include "responseparameters.h"
#include "telescope.h"

namespace everybeam::response {
/**
 * @brief Computes the response of all stations based on the response
 * parameters.
 */
void MultiStationResponse(aocommon::MC2x2F* buffer, const Telescope& telescope,
                          const ResponseParameters& response_parameters,
                          std::span<const size_t> station_indices);
}  // namespace everybeam::response
#endif  // EVERYBEAM_MULTISTATIONRESPONSE_H_
