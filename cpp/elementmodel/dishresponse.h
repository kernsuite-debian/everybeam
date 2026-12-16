// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_CPP_ELEMENTMODEL_DISHRESPONSE_H_
#define EVERYBEAM_CPP_ELEMENTMODEL_DISHRESPONSE_H_

#include <span>

#include <aocommon/matrix2x2.h>
#include <aocommon/uvector.h>

namespace everybeam::elementmodel {

/**
 * @brief Computes the beam response as set of jones matrices for a voltage
 * pattern based telescope with directions given in angular distance.
 *
 * @param buffer should have a size of angles x frequencies to receive the Jones
 * matrices.
 * @param angles_rad Angular distance between pointing direction and incoming
 * direction in radians.
 * @param frequencies The frequencies for which to calculate the
 * responses.
 */
void CalculateDishResponses(aocommon::MC2x2F* buffer,
                            std::span<const double> angles_rad,
                            std::span<const double> frequencies,
                            const aocommon::UVector<double>& coefficients,
                            double max_radius_arc_min,
                            double reference_frequency);
}  // namespace everybeam::elementmodel

#endif  // EVERYBEAM_CPP_ELEMENTMODEL_DISHRESPONSE_H_
