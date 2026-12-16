// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_BEAMNORMALISATIONMODE_H_
#define EVERYBEAM_BEAMNORMALISATIONMODE_H_

#include <string>

namespace everybeam {

/**
 * Describes how the beam is normalized:
 *   kNone: unnormalized,
 *   kPreApplied: apply the same correction as has been applied to the
 * visibilities. kAmplitude: scalar amplitude (as in OKSAR) or kFull: full
 * Jones.
 */
enum class BeamNormalisationMode {
  kNone,
  kPreApplied,
  kPreAppliedOrFull,
  kAmplitude,
  kFull
};

std::string ToString(BeamNormalisationMode mode);

BeamNormalisationMode ParseBeamNormalisationMode(const std::string& str);

}  // namespace everybeam

#endif
