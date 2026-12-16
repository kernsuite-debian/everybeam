// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "load/load_new.h"

#include "loadmeerkat.h"
#include "loadlofar.h"
#include "load.h"
#include "common/casautils.h"

namespace everybeam::load {
std::unique_ptr<Telescope> Load(const casacore::MeasurementSet& ms,
                                const Options& options) {
  switch (GetTelescopeType(ms)) {
    case kLofarTelescope:
      try {
        return LoadLofar(ms, options);
      } catch (const std::exception& e) {
        // This is temporary until LOFAR is fully supported in the new
        // implementation.
        return LoadOldTelescope(ms, options);
      }

    case kMeerKATTelescope:
      return LoadMeerkat(ms);

    default:
      return LoadOldTelescope(ms, options);
  }
}

std::unique_ptr<Telescope> LoadOldTelescope(const casacore::MeasurementSet& ms,
                                            const Options& options) {
  return std::make_unique<Telescope>(everybeam::Load(ms, options));
}
}  // namespace everybeam::load
