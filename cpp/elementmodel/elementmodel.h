// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_ELEMENTMODEL_H_
#define EVERYBEAM_ELEMENTMODEL_H_

#include <aocommon/matrix2x2.h>

#include "../stationnode.h"
#include "../common/directionlist.h"

namespace everybeam::response {
struct ResponseParameters;
}
namespace everybeam::elementmodel {

class ElementModel {
 public:
  virtual ~ElementModel() = default;

  /**
   * @brief Computes the element responses, if the beam mode requires it.
   */
  virtual void ElementResponses(
      aocommon::MC2x2F* buffer, const StationNode& station_node,
      const response::ResponseParameters& response_parameters,
      const common::DirectionList& field_directions) const = 0;

  /**
   * @brief Applies the array factor, if the beam mode requires it.
   * If the element model does not support array factor, it should leave
   * the implementation of this function empty.
   */
  virtual void ApplyArrayFactor(
      aocommon::MC2x2F* buffer, std::span<const double> reference_frequencies,
      const StationNode& station_node,
      const response::ResponseParameters& response_parameters,
      const common::DirectionList& field_directions,
      const vector3r_t& phase_reference) const = 0;

  /**
   * @brief Applies the rotation, if the beam mode requires it.
   * If the element model does not support rotation, it should leave the
   * implementation of this function empty.
   */
  virtual void ApplyRotation(
      aocommon::MC2x2F* buffer, const StationNode& station_node,
      const response::ResponseParameters& response_parameters) const = 0;

  /**
   * @brief Returns whether the element model is homogeneous.
   * For homogeneous element models, EveryBeam only computes the element
   * response for the first station and reuses it for all other stations.
   */
  virtual bool IsHomogeneous() const = 0;
};

}  // namespace everybeam::elementmodel
#endif  // EVERYBEAM_ELEMENTMODEL_H_
