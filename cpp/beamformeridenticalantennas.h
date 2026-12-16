// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_BEAMFORMERIDENTICALANTENNAS_H
#define EVERYBEAM_BEAMFORMERIDENTICALANTENNAS_H

#include "beamformer.h"

namespace everybeam {
/**
 * @brief Sub-class of \c BeamFormer assuming that all the antennas
 * have an identical \c LocalResponse.
 *
 */
class BeamFormerIdenticalAntennas : public BeamFormer {
 public:
  /**
   * @brief Construct a new BeamFormerIdenticalAntennas object
   *
   */
  BeamFormerIdenticalAntennas() : BeamFormer() {}

  /**
   * @brief Construct a new BeamFormerIdenticalAntennas object given a
   * coordinate system.
   *
   * @param coordinate_system
   */
  BeamFormerIdenticalAntennas(const StationCoordinateSystem& coordinate_system)
      : BeamFormer(coordinate_system) {}

  /**
   * @brief Construct a new BeamFormer object given a coordinate system and a
   * phase reference position
   *
   * @param coordinate_system
   * @param phase_reference_position
   */
  BeamFormerIdenticalAntennas(StationCoordinateSystem coordinate_system,
                              const vector3r_t& phase_reference_position)
      : BeamFormer(coordinate_system, phase_reference_position) {}

  BeamFormerIdenticalAntennas(const vector3r_t& phase_reference_position)
      : BeamFormer(phase_reference_position) {}

 private:
  // Compute the BeamFormer response in certain direction of arrival (ITRF, m)
  // and return (Jones) matrix of response
  void LocalResponse(aocommon::MC2x2* result,
                     const ElementResponse& element_response, double time,
                     const std::span<const double>& freqs,
                     const vector3r_t& direction,
                     const Options& options) const override;
};
}  // namespace everybeam
#endif
