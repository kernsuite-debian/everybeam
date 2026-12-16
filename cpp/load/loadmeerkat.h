// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_LOADMEERKAT_H_
#define EVERYBEAM_LOADMEERKAT_H_

#include <casacore/ms/MeasurementSets.h>

#include "telescope.h"

namespace everybeam::load {

std::unique_ptr<Telescope> LoadMeerkat(const casacore::MeasurementSet& ms);
}

#endif  // EVERYBEAM_LOADMEERKAT_H_
