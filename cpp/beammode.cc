// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "beammode.h"

#include <boost/algorithm/string/case_conv.hpp>

#include "common/types.h"

namespace everybeam {

EVERYBEAM_PUBLIC_API std::string ToString(BeamMode mode) {
  switch (mode) {
    case BeamMode::kNone:
      return "None";
    case BeamMode::kFull:
      return "Full";
    case BeamMode::kArrayFactor:
      return "ArrayFactor";
    case BeamMode::kElement:
      return "Element";
  }
  throw std::runtime_error("Invalid beam mode");
}

EVERYBEAM_PUBLIC_API BeamMode ParseBeamMode(const std::string& str) {
  const std::string lower_str = boost::algorithm::to_lower_copy(str);
  if (lower_str == "none")
    return BeamMode::kNone;
  else if (lower_str == "full" || lower_str == "default")
    return BeamMode::kFull;
  else if (lower_str == "arrayfactor" || lower_str == "array_factor")
    return BeamMode::kArrayFactor;
  else if (lower_str == "element")
    return BeamMode::kElement;
  else
    throw std::runtime_error(
        "Invalid beam mode \'" + str +
        "\', options are: None, Default, Full, ArrayFactor or Element");
}

}  // namespace everybeam
