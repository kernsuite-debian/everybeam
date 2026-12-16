// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_BEAMFORMER_H
#define EVERYBEAM_BEAMFORMER_H

#include <complex>
#include <vector>
#include <mutex>
#include <span>

#include <aocommon/uvector.h>

#include "element.h"
#include "common/types.h"
#include "common/mathutils.h"

namespace everybeam {
/**
 * @brief A BeamFormer contains a number of antennas - be it lower level
 * beamformers or elements - and can return its combined response or array
 * factor.
 *
 */
class EVERYBEAM_VISIBLE BeamFormer : public Antenna {
 public:
  /**
   * @brief Construct a new BeamFormer object
   *
   */
  BeamFormer()
      : Antenna(),
        local_phase_reference_position_(
            TransformToLocalPosition(GetPhaseReferencePosition())) {}

  /**
   * @brief Construct a new BeamFormer object.
   *
   * @param coordinate_system The coordinate system for the BeamFormer.
   * @param fixate_direction If true, create a fixed direction ElementResponse
   *        object using ElementResponse::FixateDirection().
   */
  BeamFormer(const StationCoordinateSystem& coordinate_system,
             bool fixate_direction = false)
      : Antenna(coordinate_system),
        local_phase_reference_position_(
            TransformToLocalPosition(GetPhaseReferencePosition())),
        fixate_direction_(fixate_direction) {}

  /**
   * @brief Construct a new BeamFormer object given a coordinate system and a
   * phase reference position
   */
  BeamFormer(StationCoordinateSystem coordinate_system,
             const vector3r_t& phase_reference_position)
      : Antenna(coordinate_system, phase_reference_position),
        local_phase_reference_position_(
            TransformToLocalPosition(GetPhaseReferencePosition())) {}

  BeamFormer(const vector3r_t& phase_reference_position)
      : Antenna(phase_reference_position),
        local_phase_reference_position_(
            TransformToLocalPosition(GetPhaseReferencePosition())) {}

  /**
   * @brief Add an antenna to the antennas_ array.
   *
   * @param antenna
   */
  void AddAntenna(std::shared_ptr<Antenna> antenna) {
    antennas_.push_back(std::move(antenna));
    delta_phase_reference_positions_.push_back(
        antennas_.back()->GetPhaseReferencePosition() -
        local_phase_reference_position_);
  }

  /** @return size_t The number of antennas added to the BeamFormer. */
  size_t GetNrAntennas() const { return antennas_.size(); }

  /** @return A reference to antenna at the given index. */
  const Antenna& GetAntenna(size_t index) const { return *antennas_[index]; }

  /**
   * @brief Compute the geometric response given the the phase reference
   * directions in the beam former and a direction of interest. In typical use
   * cases, the direction of interest is computed as the (frequency weighted)
   * difference between the pointing direction and the direction of interest,
   * i.e. direction = pointing_freq * pointing_dir - interest_freq *
   *
   * @param phase_reference_positions Phase reference positions.
   * @param direction The direction of interest.
   * @return The geometry response for each position.
   */
  static aocommon::UVector<std::complex<double>> ComputeGeometricResponse(
      const std::span<const vector3r_t>& phase_reference_positions,
      const std::span<const vector3r_t>& direction);

 protected:
  /**
   * Compute the BeamFormer response.
   * @param direction Direction of arrival (ITRF, m)
   * @return (Jones) matrix of response
   */
  void LocalResponse(aocommon::MC2x2* result,
                     const ElementResponse& element_response, double time,
                     const std::span<const double>& freqs,
                     const vector3r_t& direction,
                     const Options& options) const override;

  // Compute the local ArrayFactor, with ArrayFactor a vectorial
  // "representation" of a diagonal Jones matrix
  void LocalArrayFactor(aocommon::MC2x2Diag* result, double time,
                        const std::span<const double>& freqs,
                        const vector3r_t& direction,
                        const Options& options) const override;

 private:
  /**
   * @brief Transform position vector into a local position vector.
   */
  vector3r_t TransformToLocalPosition(const vector3r_t& position);

  /**
   * @brief Compute the beamformer weights based on the difference vector
   * between the pointing direction and the direction of interest. Analogous to
   * \c ComputeGeometricResponse , this difference vector should be computed as:
   * direction = pointing_freq * pointing_dir - interest_freq * interest_dir
   *
   * @param [in,out] result Storage for n_antennas_ * pointings.size()
   * containing weight matrix per antenna inside the beamformer on output.
   * @param pointing Directions of interest (ITRF)
   */
  void ComputeWeightedResponses(
      aocommon::MC2x2Diag* result,
      const std::span<const vector3r_t>& pointings) const;

  // Position in the coordinate system of the base Antenna object.
  const vector3r_t local_phase_reference_position_;

  std::vector<std::shared_ptr<Antenna>> antennas_;
  std::vector<vector3r_t> delta_phase_reference_positions_;

  bool fixate_direction_ = false;
};
}  // namespace everybeam
#endif
