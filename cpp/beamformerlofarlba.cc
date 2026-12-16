// Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "beamformerlofarlba.h"

namespace everybeam {

void BeamFormerLofarLBA::LocalArrayFactor(aocommon::MC2x2Diag* result,
                                          double time,
                                          const std::span<const double>& freqs,
                                          const vector3r_t& direction,
                                          const Options& options) const {
  // Compute the array factor of the field
  FieldArrayFactor(result, time, freqs, direction, options, element_positions_,
                   element_enabled_);
}
}  // namespace everybeam
