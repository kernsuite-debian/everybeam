// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_SINGLESTATIONRESPONSE_H_
#define EVERYBEAM_SINGLESTATIONRESPONSE_H_

#include "responseparameters.h"
#include "telescope.h"

namespace everybeam::response {
/**
 * @brief Computes the response of a single station based on the response
 * parameters.
 */
void SingleStationResponse(aocommon::MC2x2F* buffer, const Telescope& telescope,
                           const ResponseParameters& response_parameters,
                           size_t station_id);
}  // namespace everybeam::response
#endif  // EVERYBEAM_SINGLESTATIONRESPONSE_H_
