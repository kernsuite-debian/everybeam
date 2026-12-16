// phasedarraypoint.h: class for computing the directional telescope
// responses for OSKAR and LOFAR telescope(s)
//
// Copyright (C) 2021 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_POINTRESPONSE_PHASEDARRAYPOINT_H_
#define EVERYBEAM_POINTRESPONSE_PHASEDARRAYPOINT_H_

#include <aocommon/matrix2x2.h>
#include <casacore/measures/Measures/MDirection.h>

#include "pointresponse.h"
#include "../common/types.h"
#include "../beamnormalisationmode.h"
#include "../phasedarrayresponse.h"
#include "../telescope/phasedarray.h"

namespace everybeam {
namespace pointresponse {

class EVERYBEAM_VISIBLE PhasedArrayPoint : public PointResponse {
 public:
  PhasedArrayPoint(const telescope::PhasedArray& phased_array, double time);

  /**
   * @brief Get beam response for a given station at a prescribed ra, dec
   * position.
   * NOTE: the \param ra, \param dec input values are only used if values are
   * different from the cached values. Direction values in cache along with the
   * ITRF directions can be precomputed with UpdateITRFVectors for efficiency.
   * NOTE: CalculateStation complies with the standard
   * threading rules, but does not guarantee thread-safety itself for efficiency
   * reasons. The caller is responsible to ensure this.
   *
   * @param response_matrices Buffer with a size of freqs.size() to receive the
   * beam responses.
   */
  void Response(BeamMode beam_mode, aocommon::MC2x2F* response_matrices,
                double ra, double dec, std::span<const double> freqs,
                size_t station_idx, size_t field_id) final override;

  /**
   * @brief Get beam response for a given station at a prescribed ra, dec
   * position.
   * NOTE: the \param ra, \param dec input values are only used if values are
   * different from the cached values. Direction values in cache along with the
   * ITRF directions can be precomputed with UpdateITRFVectors for efficiency.
   * NOTE: CalculateStation complies with the standard
   * threading rules, but does not guarantee thread-safety itself for efficiency
   * reasons. The caller is responsible to ensure this.
   *
   * @param response_matrix Buffer with a size of 4 complex floats to receive
   * the beam response
   */
  void Response(BeamMode beam_mode, std::complex<float>* response_matrix,
                double ra, double dec, double freq, size_t station_idx,
                size_t field_id) final override;

  /**
   * @brief Compute beam response. Optional beam normalisation is
   * done in this function
   *
   * @param beam_mode BeamMode, can be any of kNone, kFull, kArrayFactor or
   * kElement
   * @param station_idx Station index for which to compute the beam response.
   * @param freqs Freq [Hz]
   * @param direction Direction in ITRF
   * @return aocommon::MC2x2
   */
  void Response(aocommon::MC2x2* result, BeamMode beam_mode, size_t station_idx,
                std::span<const double> freqs,
                const vector3r_t& direction) final override;

  aocommon::MC2x2 Response(BeamMode beam_mode, size_t station_idx, double freqs,
                           const vector3r_t& direction) final override {
    aocommon::MC2x2 result;
    Response(&result, beam_mode, station_idx, std::span(&freqs, 1), direction);
    return result;
  }

  /**
   * @brief Compute the unnormalised response.
   */
  void UnnormalisedResponse(aocommon::MC2x2* result, BeamMode beam_mode,
                            size_t station_idx,
                            const std::span<const double>& freqs,
                            const vector3r_t& direction,
                            const vector3r_t& station0,
                            const vector3r_t& tile0) const;

  aocommon::MC2x2 UnnormalisedResponse(BeamMode beam_mode, size_t station_idx,
                                       double frequency,
                                       const vector3r_t& direction,
                                       const vector3r_t& station0,
                                       const vector3r_t& tile0) const;

  /**
   * @brief Convenience method for computing the element response, for a
   * prescribed element index.
   *
   * @param station_idx Station index
   * @param freq Frequency (Hz)
   * @param direction Direction in ITRF
   * @param element_idx Element index
   * @return aocommon::MC2x2
   */
  void ElementResponse(aocommon::MC2x2* result, size_t station_idx,
                       const std::span<const double>& freqs,
                       const vector3r_t& direction, size_t element_idx) const;

  aocommon::MC2x2 ElementResponse(size_t station_idx, double frequency,
                                  const vector3r_t& direction,
                                  size_t element_idx) const {
    aocommon::MC2x2 result;
    ElementResponse(&result, station_idx, std::span(&frequency, 1), direction,
                    element_idx);
    return result;
  }

  /**
   * @brief Use local east-north-up system (true) or global coordinate
   * system (false).
   */
  void SetUseLocalCoordinateSystem(bool is_local) { is_local_ = is_local; };
  bool GetUseLocalCoordinateSystem() const { return is_local_; };

  /**
   * @brief Apply paralactic rotation when computing the full response or the
   * element response?
   */
  void SetParalacticRotation(bool rotate) { rotate_ = rotate; }
  bool GetParalacticRotation() const { return rotate_; };

 private:
  vector3r_t CalculateItrfVectors(double ra, double dec) const;

  /**
   * @brief Update ITRF coordinates for reference station and reference tile
   * direction. Member function leaves the responsibility for providing the
   * mutex to the caller.
   */
  void UpdateTime(double time) override;

  PhasedArrayResponse phased_array_response_;

  std::mutex mutex_;

  // Local east-north-up or global coordinate system?
  bool is_local_;

  // Apply paralactic rotation?
  bool rotate_;

  /// NCP value for the current time.
  vector3r_t ncp_;

  double time_;
};

}  // namespace pointresponse
}  // namespace everybeam

#endif  // EVERYBEAM_POINTRESPONSE_PHASEDARRAYPOINT_H_
