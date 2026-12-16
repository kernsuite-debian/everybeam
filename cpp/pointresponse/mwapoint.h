// mwapoint.h: Class for computing the MWA beam response at given
// point
//
// Copyright (C) 2021 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_POINTRESPONSE_MWAPOINT_H_
#define EVERYBEAM_POINTRESPONSE_MWAPOINT_H_

#include <mutex>
#include <optional>

#include <casacore/measures/Measures/MCDirection.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MeasConvert.h>

#include "pointresponse.h"
#include "../mwabeam/tilebeam2016.h"

namespace everybeam {
namespace pointresponse {

class MWAPoint final : public PointResponse {
 public:
  MWAPoint(const telescope::Telescope* telescope_ptr, double time)
      : PointResponse(telescope_ptr), time_(time) {
    UpdateTime(time);
  };

  /**
   * @brief Get beam response for a given station at a prescribed ra, dec
   * position.
   * NOTE: function complies with the standard
   * threading rules, but does not guarantee thread-safety itself for efficiency
   * reasons. The caller is responsible to ensure this.
   *
   * @param buffer Buffer with a size of 4 complex floats to receive the beam
   * response
   * @param ra Right ascension (rad)
   * @param dec Declination (rad)
   * @param freq Frequency (Hz)
   * @param station_idx Station index
   * @param field_id
   */
  void Response(BeamMode beam_mode, std::complex<float>* buffer, double ra,
                double dec, double freq, size_t station_idx,
                size_t field_id) override;

  void Response(BeamMode beam_mode, aocommon::MC2x2F* response_matrix,
                double ra, double dec, std::span<const double> freqs,
                size_t station_id, size_t field_id) final;

  void ResponseAllStations(BeamMode beam_mode,
                           aocommon::MC2x2F* response_matrices, double ra,
                           double dec, std::span<const double> freqs,
                           size_t field_id) override {
    HomogeneousAllStationsResponse(beam_mode, response_matrices, ra, dec, freqs,
                                   field_id);
  }

  void ResponseAllStations(BeamMode beam_mode, std::complex<float>* buffer,
                           double ra, double dec, double freq,
                           size_t field_id) override {
    HomogeneousAllStationsResponse(beam_mode, buffer, ra, dec, freq, field_id);
  }

  /**
   * ITRF versions of Response().
   */
  void Response(aocommon::MC2x2* result, BeamMode beam_mode, size_t station_idx,
                std::span<const double> freqs,
                const vector3r_t& itrf_direction) final;

  aocommon::MC2x2 Response(BeamMode beam_mode, size_t station_idx, double freq,
                           const vector3r_t& itrf_direction) final;

 private:
  void UpdateTime(double time) override;
  void ResponseDouble(BeamMode beam_mode, aocommon::MC2x2* response_matrix,
                      double ra, double dec, std::span<const double> freqs,
                      size_t station_id, size_t field_id);

  std::optional<everybeam::mwabeam::TileBeam2016> tile_beam_;

  casacore::MDirection::Ref j2000_ref_;
  casacore::MDirection::Convert j2000_to_hadecref_;
  casacore::MDirection::Convert j2000_to_azelgeoref_;

  double arr_latitude_;
  double time_;
};
}  // namespace pointresponse
}  // namespace everybeam

#endif  // EVERYBEAM_POINTRESPONSE_MWAPOINT_H_
