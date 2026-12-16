// Station.cc: Representation of the station beam former.
//
// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "station.h"
#include "common/mathutils.h"
#include "coords/itrfdirection.h"
#include "beamformerlofar.h"

using namespace everybeam;
using everybeam::coords::ITRFDirection;

constexpr double kInvalidTime = -1;

Station::Station(const std::string& name, const vector3r_t& position,
                 const Options& options)
    : name_(name),
      position_(position),
      phase_reference_(position),
      element_response_(ElementResponse::GetInstance(options, name)) {}

void Station::SetAntenna(std::unique_ptr<Antenna> antenna) {
  antenna_ = std::move(antenna);

  // Determine all BeamFormers in the Antenna hierarchy.
  std::vector<const Antenna*> antenna_hierarchy;

  const Antenna* antenna_ptr = antenna_.get();
  while (auto* beamformer = dynamic_cast<const BeamFormer*>(antenna_ptr)) {
    antenna_ptr = &beamformer->GetAntenna(0);
    antenna_hierarchy.push_back(beamformer);
  }

  // If we can cast to BeamFormerLofar, then get its Element and add the
  // beamformer to the hierarchy. Transform the Element with the
  // coordinate system of the HBA/LBA beam former below.
  // Also, convert the original ElementHamaker object to an Element object.
  // TODO: Investigate why this conversion is needed.
  if (auto* beamformer_lofar =
          dynamic_cast<const BeamFormerLofar*>(antenna_ptr)) {
    element_ = std::make_unique<Element>(*beamformer_lofar->GetElement());
    antenna_hierarchy.push_back(beamformer_lofar);
  } else {
    const Element* element_ptr = dynamic_cast<const Element*>(antenna_ptr);
    element_ = std::make_unique<Element>(*element_ptr);
  }

  // Apply the transformations for the BeamFormers from bottom to top.
  for (auto it = antenna_hierarchy.rbegin(); it != antenna_hierarchy.rend();
       ++it) {
    element_->Transform((*it)->GetCoordinateSystem());
  }

  // If there is at most one BeamFormer, all elements have equal transformations
  // and ComputeElementResponse will work with is_local = false.
  all_elements_have_equal_transformations_ = antenna_hierarchy.size() <= 1;
}

void Station::ComputeElementResponse(aocommon::MC2x2* result, double time,
                                     std::span<const double> freqs,
                                     const vector3r_t& direction, size_t id,
                                     bool is_local, bool rotate,
                                     const vector3r_t& ncp) const {
  Antenna::Options options;
  options.rotate = rotate;

  if (rotate) {
    options.east = normalize(cross(ncp, direction));
    options.north = cross(direction, options.east);
  }

  if (is_local) {
    element_->LocalResponse(result, *element_response_, time, freqs, direction,
                            id, options);
  } else if (id == element_->GetElementID() ||
             all_elements_have_equal_transformations_) {
    element_->ResponseID(result, *element_response_, time, freqs, direction, id,
                         options);
  } else {
    throw std::runtime_error(
        "Station::ComputeElementResponse: Cannot compute element response "
        "since elements have different transformations.");
  }
}

void Station::ComputeElementResponse(aocommon::MC2x2* result, double time,
                                     std::span<const double> freqs,
                                     const vector3r_t& direction, bool is_local,
                                     bool rotate, const vector3r_t& ncp) const {
  ComputeElementResponse(result, time, freqs, direction,
                         element_->GetElementID(), is_local, rotate, ncp);
}

void Station::Response(aocommon::MC2x2* result, double time,
                       std::span<const double> freqs,
                       const vector3r_t& direction,
                       std::span<const double> reference_freqs,
                       const vector3r_t& station0, const vector3r_t& tile0,
                       const bool rotate, const vector3r_t& ncp) const {
  Antenna::Options options;
  options.reference_freqs = reference_freqs;
  options.station0 = station0;
  options.tile0 = tile0;
  options.rotate = rotate;

  if (rotate) {
    options.east = normalize(cross(ncp, direction));
    options.north = cross(direction, options.east);
  }

  antenna_->Response(result, *element_response_, time, freqs, direction,
                     options);
}

void Station::Response(aocommon::MC2x2* result, BeamMode mode, double time,
                       std::span<const double> freqs,
                       const vector3r_t& direction,
                       std::span<const double> reference_freqs,
                       const vector3r_t& station0, const vector3r_t& tile0,
                       const bool is_local, const bool rotate,
                       const vector3r_t& ncp) const {
  switch (mode) {
    case BeamMode::kNone:
      std::fill_n(result, freqs.size(), aocommon::MC2x2::Unity());
      break;
    case BeamMode::kFull:
      Response(result, time, freqs, direction, reference_freqs, station0, tile0,
               rotate, ncp);
      break;
    case BeamMode::kArrayFactor: {
      std::vector<aocommon::MC2x2Diag> array_factor(freqs.size());
      ArrayFactor(array_factor.data(), time, freqs, direction, reference_freqs,
                  station0, tile0);
      for (size_t f = 0; f < freqs.size(); f++) {
        result[f] = aocommon::MC2x2(array_factor[f]);
      }
    } break;
    case BeamMode::kElement:
      ComputeElementResponse(result, time, freqs, direction, is_local, rotate,
                             ncp);
      break;
    default:
      throw std::runtime_error("Invalid mode");
  }
}

void Station::ArrayFactor(aocommon::MC2x2Diag* result, double time,
                          std::span<const double> freqs,
                          const vector3r_t& direction,
                          std::span<const double> reference_freqs,
                          const vector3r_t& station0,
                          const vector3r_t& tile0) const {
  assert(freqs.size() == reference_freqs.size());
  Antenna::Options options;
  options.reference_freqs = reference_freqs;
  options.station0 = station0;
  options.tile0 = tile0;
  antenna_->ArrayFactor(result, time, freqs, direction, options);
}

// When called from the C++ interface, the NCP is already cached.
// However, when called through the Python interface, only a reference
// to the station is retained, so the cache is not preserved, slowing
// down the code.
vector3r_t Station::Ncp(double time) {
  static thread_local double cached_time =
      std::numeric_limits<double>::quiet_NaN();
  static thread_local vector3r_t cached_ncp;
  if (time != cached_time) {
    cached_ncp = coords::ITRFDirection(vector3r_t{0.0, 0.0, 1.0}).at(time);
    cached_time = time;
  }
  return cached_ncp;
}