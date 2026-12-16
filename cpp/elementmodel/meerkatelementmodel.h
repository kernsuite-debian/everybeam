// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_MEERKATELEMENTMODEL_H_
#define EVERYBEAM_MEERKATELEMENTMODEL_H_

#include "elementmodel.h"

namespace everybeam::elementmodel {

class MeerKatElementModel final : public ElementModel {
 public:
  /**
   * @brief Computes the response of a single MeerKAT dish based on the response
   * parameters.
   */
  void ElementResponses(
      aocommon::MC2x2F* buffer, const StationNode& station_node,
      const response::ResponseParameters& response_parameters,
      const common::DirectionList& field_directions) const final override;
  void ApplyArrayFactor(
      [[maybe_unused]] aocommon::MC2x2F* buffer,
      [[maybe_unused]] std::span<const double> reference_frequencies,
      [[maybe_unused]] const StationNode& station_node,
      [[maybe_unused]] const response::ResponseParameters& response_parameters,
      [[maybe_unused]] const common::DirectionList& field_directions,
      [[maybe_unused]] const vector3r_t& phase_reference) const final override {
    // Do nothing for MeerKAT.
  }
  void ApplyRotation([[maybe_unused]] aocommon::MC2x2F* buffer,
                     [[maybe_unused]] const StationNode& station_node,
                     [[maybe_unused]] const response::ResponseParameters&
                         response_parameters) const final override {
    // Do nothing for MeerKAT.
  }
  bool IsHomogeneous() const final { return true; };
};

}  // namespace everybeam::elementmodel

#endif  // EVERYBEAM_MEERKATELEMENTMODEL_H_
