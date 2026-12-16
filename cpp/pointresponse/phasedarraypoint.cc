// Copyright (C) 2021 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "phasedarraypoint.h"
#include "../telescope/phasedarray.h"
#include "../common/types.h"

#include "./../coords/itrfdirection.h"
#include "./../coords/itrfconverter.h"

#include <limits>
namespace everybeam {

using telescope::PhasedArray;

namespace pointresponse {

PhasedArrayPoint::PhasedArrayPoint(const PhasedArray& phased_array, double time)
    : PointResponse(&phased_array),
      phased_array_response_(phased_array),
      is_local_(false),
      rotate_(true),
      ncp_(Station::Ncp(time)),
      time_(time) {
  UpdateTime(time);
}

void PhasedArrayPoint::Response(BeamMode beam_mode,
                                aocommon::MC2x2F* response_matrices, double ra,
                                double dec, std::span<const double> freqs,
                                size_t station_idx,
                                [[maybe_unused]] size_t field_id) {
  const vector3r_t itrf_direction = CalculateItrfVectors(ra, dec);

  std::vector<aocommon::MC2x2> gain_matrix(freqs.size());
  UnnormalisedResponse(gain_matrix.data(), beam_mode, station_idx, freqs,
                       itrf_direction, phased_array_response_.GetStation0(),
                       phased_array_response_.GetTile0());

  for (size_t f = 0; f < freqs.size(); ++f) {
    aocommon::MC2x2F inverse_central_gain;

    const bool apply_normalisation =
        phased_array_response_.CalculateBeamNormalisation(
            beam_mode, time_, freqs[f], station_idx, ncp_,
            inverse_central_gain);

    if (apply_normalisation) {
      response_matrices[f] =
          inverse_central_gain * aocommon::MC2x2F(gain_matrix[f]);
    } else {
      response_matrices[f] = aocommon::MC2x2F(gain_matrix[f]);
    }
  }
}

void PhasedArrayPoint::Response(BeamMode beam_mode,
                                std::complex<float>* response_matrix, double ra,
                                double dec, double freq, size_t station_idx,
                                [[maybe_unused]] size_t field_id) {
  aocommon::MC2x2F result;
  Response(beam_mode, &result, ra, dec, std::span(&freq, 1), station_idx,
           field_id);
  result.AssignTo(response_matrix);
}

void PhasedArrayPoint::Response(aocommon::MC2x2* result, BeamMode beam_mode,
                                size_t station_idx,
                                std::span<const double> freqs,
                                const vector3r_t& direction) {
  UnnormalisedResponse(result, beam_mode, station_idx, freqs, direction,
                       phased_array_response_.GetStation0(),
                       phased_array_response_.GetTile0());

  // Conversion to MC2x2 (double) for inverse_central_gain needed
  for (size_t f = 0; f < freqs.size(); ++f) {
    aocommon::MC2x2F inverse_central_gain;
    const bool apply_normalisation =
        phased_array_response_.CalculateBeamNormalisation(
            beam_mode, time_, freqs[f], station_idx, ncp_,
            inverse_central_gain);
    if (apply_normalisation) {
      result[f] = aocommon::MC2x2(inverse_central_gain) * result[f];
    }
  }
}

void PhasedArrayPoint::UnnormalisedResponse(
    aocommon::MC2x2* result, BeamMode beam_mode, size_t station_idx,
    const std::span<const double>& freqs, const vector3r_t& direction,
    const vector3r_t& station0, const vector3r_t& tile0) const {
  const PhasedArray& phased_array = phased_array_response_.GetPhasedArray();

  std::span<const double> reference_freqs;
  // Avoid allocating the vector unnecessarily
  std::vector<double> subband_freqs;
  if (phased_array.GetOptions().use_channel_frequency) {
    reference_freqs = freqs;
  } else {
    subband_freqs.assign(freqs.size(), phased_array.GetSubbandFrequency());
    reference_freqs = subband_freqs;
  }

  phased_array.GetStation(station_idx)
      .Response(result, beam_mode, time_, freqs, direction, reference_freqs,
                station0, tile0, is_local_, rotate_, ncp_);
}

// Inlining this function causes issues, likely because of different
// ABIs of span between gcc versions 9 and 10.
aocommon::MC2x2 PhasedArrayPoint::UnnormalisedResponse(
    BeamMode beam_mode, size_t station_idx, double frequency,
    const vector3r_t& direction, const vector3r_t& station0,
    const vector3r_t& tile0) const {
  const PhasedArray& phased_array = phased_array_response_.GetPhasedArray();
  const double reference_frequency =
      phased_array.GetOptions().use_channel_frequency
          ? frequency
          : phased_array.GetSubbandFrequency();

  aocommon::MC2x2 result;
  phased_array.GetStation(station_idx)
      .Response(&result, beam_mode, time_, std::span(&frequency, 1), direction,
                std::span(&reference_frequency, 1), station0, tile0, is_local_,
                rotate_, ncp_);
  return result;
}

void PhasedArrayPoint::ElementResponse(aocommon::MC2x2* result,
                                       size_t station_idx,
                                       const std::span<const double>& freqs,
                                       const vector3r_t& direction,
                                       size_t element_idx) const {
  phased_array_response_.GetPhasedArray()
      .GetStation(station_idx)
      .ComputeElementResponse(result, time_, freqs, direction, element_idx,
                              is_local_, rotate_, ncp_);
}

vector3r_t PhasedArrayPoint::CalculateItrfVectors(double ra, double dec) const {
  const coords::ItrfConverter itrf_converter(time_);
  return itrf_converter.RaDecToItrf(ra, dec);
}

void PhasedArrayPoint::UpdateTime(double time) {
  time_ = time;
  const coords::ItrfConverter itrf_converter(time);
  phased_array_response_.UpdateItrfVectors(itrf_converter);
  ncp_ = Station::Ncp(time);
}

}  // namespace pointresponse
}  // namespace everybeam
