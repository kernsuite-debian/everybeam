// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "beamnormalisationmode.h"

#include <boost/algorithm/string/case_conv.hpp>

#include "common/types.h"

namespace everybeam {

EVERYBEAM_PUBLIC_API std::string ToString(BeamNormalisationMode mode) {
  switch (mode) {
    case BeamNormalisationMode::kNone:
      return "None";
    case BeamNormalisationMode::kPreApplied:
      return "PreApplied";
    case BeamNormalisationMode::kPreAppliedOrFull:
      return "PreAppliedOrFull";
    case BeamNormalisationMode::kAmplitude:
      return "Amplitude";
    case BeamNormalisationMode::kFull:
      return "Full";
  }
  throw std::runtime_error("Invalid beam normalisation mode");
}

EVERYBEAM_PUBLIC_API BeamNormalisationMode
ParseBeamNormalisationMode(const std::string& str) {
  const std::string lower_str = boost::algorithm::to_lower_copy(str);
  if (lower_str == "none")
    return BeamNormalisationMode::kNone;
  else if (lower_str == "preapplied" || lower_str == "pre_applied")
    return BeamNormalisationMode::kPreApplied;
  else if (lower_str == "preappliedorfull" ||
           lower_str == "preapplied_or_full" ||
           lower_str == "pre_applied_or_full")
    return BeamNormalisationMode::kPreAppliedOrFull;
  else if (lower_str == "amplitude")
    return BeamNormalisationMode::kAmplitude;
  else if (lower_str == "full")
    return BeamNormalisationMode::kFull;
  else
    throw std::runtime_error(
        "Invalid beam normalisation mode \'" + str +
        "\', options are: None, PreApplied, Amplitude or Full");
}

}  // namespace everybeam
