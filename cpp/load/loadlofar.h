// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_LOADLOFAR_H_
#define EVERYBEAM_LOADLOFAR_H_

#include <casacore/ms/MeasurementSets.h>

#include "telescope.h"

namespace everybeam::load {

std::unique_ptr<Telescope> LoadLofar(const casacore::MeasurementSet& ms,
                                     const Options& options);
}

#endif  // EVERYBEAM_LOADLOFAR_H_
