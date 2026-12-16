// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_DIPOLEELEMENTMODEL_H_
#define EVERYBEAM_DIPOLEELEMENTMODEL_H_

#include <memory>

#include "elementmodel.h"
#include "elementresponse.h"

namespace everybeam::elementmodel {

class DipoleElementModel final : public ElementModel {
 public:
  /**
   * @brief constructs a dipole element model.
   *
   * @param antenna_rotation_offset Angle offset in the xy-plane wrt. the
   * station x-axis  (rad)
   * @param coefficient_name Name of the antenna coefficients ("HBA" or "LBA").
   */
  explicit DipoleElementModel(std::unique_ptr<ElementResponse> element_response,
                              double antenna_rotation_offset)
      : element_response_(std::move(element_response)),
        antenna_rotation_offset_(antenna_rotation_offset){};

  /**
   * @brief Computes the element response using the dipole model based on the
   * response parameters.
   */
  void ElementResponses(
      aocommon::MC2x2F* buffer, const StationNode& station_node,
      const response::ResponseParameters& response_parameters,
      const common::DirectionList& field_directions) const final override;

  void ApplyArrayFactor(aocommon::MC2x2F* buffer,
                        std::span<const double> reference_frequencies,
                        const StationNode& station_node,
                        const response::ResponseParameters& response_parameters,
                        const common::DirectionList& field_directions,
                        const vector3r_t& phase_reference) const final override;

  void ApplyRotation(aocommon::MC2x2F* buffer, const StationNode& station_node,
                     const response::ResponseParameters& response_parameters)
      const final override;

  bool IsHomogeneous() const final override { return false; };

 private:
  /**
   * @brief Applies the station-level array factor to a buffer of polarization
   * response matrices.
   *
   * This function computes and applies the geometric array factor for a station
   * with element enable/disable flag. The resulting averaged XX and YY
   * responses are applied to each entry of the buffer.
   *
   * @param buffer should have a size of times x directions x frequencies to
   * receive and update the Jones matrices. Each entry is multiplied by the
   * computed array factor.
   */
  static void ApplyStationArrayFactor(
      aocommon::MC2x2F* buffer, const StationNode& station_node,
      const response::ResponseParameters& response_parameters,
      const std::vector<vector3r_t>& delta_directions);

  /**
   * @brief Applies a phase-reference correction to a buffer of polarization
   * response matrices.
   *
   * This function computes and applies a geometric phase correction based on a
   * specified phase-reference position. The phase difference between the
   * station's coordinate-system origin and the provided phase reference is used
   * to compute a per-direction phasor. This phasor is then applied to the XX
   * and YY components of each Jones matrix in the buffer.
   *
   * @param buffer Should have a size of times × directions × frequencies to
   * receive and update the Jones matrices. Each entry is multiplied by the
   * computed phase-correction phasor.
   *
   * @param phase_reference The reference position (in global coordinates) to
   * which the station's phase should be aligned.
   */
  static void ApplyPhaseReferenceCorrection(
      aocommon::MC2x2F* buffer, const StationNode& station_node,
      const response::ResponseParameters& response_parameters,
      const std::vector<vector3r_t>& delta_directions,
      const vector3r_t& phase_reference);

  std::unique_ptr<ElementResponse> element_response_;
  double antenna_rotation_offset_;
};

}  // namespace everybeam::elementmodel

#endif  // EVERYBEAM_HAMAKERELEMENTMODEL_H_
