// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_LOAD_NEW_H_
#define EVERYBEAM_LOAD_NEW_H_

#include <casacore/ms/MeasurementSets.h>

#include "telescope.h"
#include "options.h"

namespace everybeam::load {

std::unique_ptr<Telescope> Load(const casacore::MeasurementSet& ms,
                                const Options& options);
std::unique_ptr<Telescope> LoadOldTelescope(const casacore::MeasurementSet& ms,
                                            const Options& options);

}  // namespace everybeam::load

#endif  // EVERYBEAM_LOAD_NEW_H_
