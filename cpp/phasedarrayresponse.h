// phasedarrayresponse.h: Common functionality for PhasedArrayPoint and
// PhasedArrayGrid.
//
// Copyright (C) 2021 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_PHASEDARRAYRESPONSE_PHASEDARRAYRESPONSE_H_
#define EVERYBEAM_PHASEDARRAYRESPONSE_PHASEDARRAYRESPONSE_H_

#include <aocommon/matrix2x2.h>
#include <casacore/measures/Measures/MDirection.h>

#include "common/types.h"
#include "coords/itrfconverter.h"
#include "beammode.h"
#include "beamnormalisationmode.h"
#include "telescope/phasedarray.h"

namespace everybeam {

/**
 * @brief Class containing shared functionality and member variables
 * for phased array beamformer responses.
 *
 * TODO: this class might migrate to a better suited namespace in the future.
 */
class PhasedArrayResponse {
 public:
  PhasedArrayResponse(const telescope::PhasedArray& phasedarray);

  ~PhasedArrayResponse() = default;

  /**
   * @brief Determine whether beam normalisation should be applied,
   * and calculate inverse central gain if it should.
   *
   * @param beam_mode Requested beam mode (kNone, kFull, kArrayFactor, kElement)
   * @param time Time (J2000,s)
   * @param frequency Frequency (Hz)
   * @param station_index Station index
   * @param ncp Pre-computed NCP value for the given time.
   * @param inverse_gain Inverse central gain with which to normalize beam.
   * @return Is beam normalisation required?
   */
  bool CalculateBeamNormalisation(BeamMode beam_mode, double time,
                                  double frequency, size_t station_index,
                                  const vector3r_t& ncp,
                                  aocommon::MC2x2F& inverse_gain) const;

  const telescope::PhasedArray& GetPhasedArray() const { return phased_array_; }

  const vector3r_t& GetStation0() const { return station0_; }
  const vector3r_t& GetTile0() const { return tile0_; }

  void UpdateItrfVectors(const coords::ItrfConverter& itrf_converter) {
    station0_ = itrf_converter.ToItrf(phased_array_.GetDelayDirection());
    tile0_ = itrf_converter.ToItrf(phased_array_.GetTileBeamDirection());
    diff_beam_centre_ =
        itrf_converter.ToItrf(phased_array_.GetPreappliedBeamDirection());
  }

 private:
  const telescope::PhasedArray& phased_array_;

  vector3r_t station0_;
  vector3r_t tile0_;
  vector3r_t diff_beam_centre_;
};
}  // namespace everybeam

#endif  // EVERYBEAM_PHASEDARRAYRESPONSE_PHASEDARRAYRESPONSE_H_
