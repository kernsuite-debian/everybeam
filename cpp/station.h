// station.h: Representation of the station beam former.
//
// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_STATION_H
#define EVERYBEAM_STATION_H

// \file
// Representation of the station beam former.

#include "elementresponse.h"
#include "antenna.h"
#include "beammode.h"
#include "beamformer.h"
#include "common/types.h"
#include "options.h"
#include <memory>
#include <vector>

#include <aocommon/matrix2x2diag.h>
#include <aocommon/matrix2x2.h>

namespace everybeam {

class EVERYBEAM_VISIBLE Station final {
 public:
  /*!
   *  \brief Construct a new Station instance.
   *
   *  \param name Name of the station.
   *  \param position Position of the station (ITRF, m).
   */
  Station(const std::string& name, const vector3r_t& position,
          const Options& options = Options());

  //! Return the name of the station.
  const std::string& GetName() const { return name_; }

  //! Return the position of the station (ITRF, m).
  const vector3r_t& GetPosition() const { return position_; }

  /*!
   *  \brief Set the phase reference position. This is the position where the
   *  delay of the incoming plane wave is assumed to be zero.
   *
   *  \param reference Phase reference position (ITRF, m).
   *
   *  By default, it is assumed the position of the station is also the phase
   *  reference position. Use this method to set the phase reference position
   *  explicitly when this assumption is false.
   */
  void SetPhaseReference(const vector3r_t& reference) {
    phase_reference_ = reference;
  }

  //! Return the phase reference position (ITRF, m). \see
  //! Station::setPhaseReference()
  const vector3r_t& GetPhaseReference() const { return phase_reference_; }

  /**
   *  \brief Compute the full response of the station for a plane wave of
   * frequency \p freq, arriving from direction \p direction, with the %station
   * beam former steered towards \p station0, and, for HBA stations, the analog
   *  %tile beam former steered towards \p tile0. For LBA stations, \p tile0
   *  has no effect.
   *
   *  \param result A buffer of size freqs that contains the computed %station
   *  responses.
   *  \param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   *  \param freqs Frequencies of the plane wave (Hz).
   *  \param direction Direction of arrival (ITRF, m).
   *  \param reference_freqs %Station beam former reference frequencies (Hz).
   *  Must be the same size as freqs.
   *  \param station0 %Station beam former reference direction (ITRF, m).
   *  \param tile0 Tile beam former reference direction (ITRF, m).
   *  \param tile0 Tile beam former reference direction (ITRF, m).
   *  \param rotate Boolean deciding if paralactic rotation should be applied.
   *  \param ncp Pre-computed NCP value for the given time. Only used when
   *  rotate is true.
   *
   *  For any given sub-band, the (%LOFAR) station beam former computes weights
   *  for a single reference frequency. Usually, this reference frequency is
   *  the center frequency of the sub-band. For any frequency except the
   *  reference frequency, these weights are an approximation. This aspect of
   *  the system is taken into account in the computation of the response.
   *  Therefore, both the frequency of interest \p freq and the reference
   *  frequency \p freq0 need to be specified.
   *
   *  The directions \p direction, \p station0, and \p tile0 are vectors that
   *  represent a direction of \e arrival. These vectors have unit length and
   *  point \e from the ground \e towards the direction from which the plane
   *  wave arrives.
   */
  void Response(aocommon::MC2x2* result, double time,
                std::span<const double> freqs, const vector3r_t& direction,
                std::span<const double> reference_freqs,
                const vector3r_t& station0, const vector3r_t& tile0,
                const bool rotate, const vector3r_t& ncp) const;

  aocommon::MC2x2 Response(double time, double freq,
                           const vector3r_t& direction, double freq0,
                           const vector3r_t& station0, const vector3r_t& tile0,
                           const bool rotate, const vector3r_t& ncp) const {
    aocommon::MC2x2 result;
    Response(&result, time, std::span(&freq, 1), direction,
             std::span(&freq0, 1), station0, tile0, rotate, ncp);
    return result;
  }

  /**
   * \brief This method is similar to the above Response() function, but adds
   * parameter \p mode to request the response for a specific mode.
   * \see BeamMode.
   */
  void Response(aocommon::MC2x2* result, BeamMode mode, double time,
                std::span<const double> freqs, const vector3r_t& direction,
                std::span<const double> reference_freqs,
                const vector3r_t& station0, const vector3r_t& tile0,
                const bool is_local, const bool rotate,
                const vector3r_t& ncp) const;

  aocommon::MC2x2 Response(BeamMode mode, double time, double freq,
                           const vector3r_t& direction, double freq0,
                           const vector3r_t& station0, const vector3r_t& tile0,
                           const bool is_local, const bool rotate,
                           const vector3r_t& ncp) const {
    aocommon::MC2x2 result;
    Response(&result, mode, time, std::span(&freq, 1), direction,
             std::span(&freq0, 1), station0, tile0, is_local, rotate, ncp);
    return result;
  }

  /*!
   *  \brief Compute the array factor of the station for a plane wave of
   *  frequency \p freq, arriving from direction \p direction, with the
   *  %station beam former steered towards \p station0, and, for HBA stations
   *  the analog %tile beam former steered towards \p tile0. For LBA stations,
   *  \p tile0 has no effect.
   *
   *  \param result A buffer of size freqs that contains the computed array
   *  factors.
   *  \param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   *  \param freqs Frequencies of the plane wave (Hz).
   *  \param direction Direction of arrival (ITRF, m).
   *  \param reference_freqs %Station beam former reference frequencies (Hz).
   *  Must be the same size as freqs.
   *  \param station0 %Station beam former reference direction (ITRF, m).
   *  \param tile0 Tile beam former reference direction (ITRF, m).
   *
   *  For any given sub-band, the (%LOFAR) station beam former computes weights
   *  for a single reference frequency. Usually, this reference frequency is
   *  the center frequency of the sub-band. For any frequency except the
   *  reference frequency, these weights are an approximation. This aspect of
   *  the system is taken into account in the computation of the response.
   *  Therefore, both the frequency of interest \p freq and the reference
   *  frequency \p freq0 need to be specified.
   *
   *  The directions \p direction, \p station0, and \p tile0 are vectors that
   *  represent a direction of \e arrival. These vectors have unit length and
   *  point \e from the ground \e towards the direction from which the plane
   *  wave arrives.
   */
  void ArrayFactor(aocommon::MC2x2Diag* result, double time,
                   std::span<const double> freqs, const vector3r_t& direction,
                   std::span<const double> reference_freqs,
                   const vector3r_t& station0, const vector3r_t& tile0) const;

  /*!
   *  \name Convenience member functions
   *  These member functions perform the same function as the corresponding
   *  non-template member functions, for a list of frequencies or (frequency,
   *  reference frequency) pairs.
   */
  // @{

  /*!
   *  \brief Convenience method to compute the response of the station for a
   *  list of frequencies, and a fixed reference frequency.
   *
   *  \param count Number of frequencies.
   *  \param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   *  \param freq Input iterator for a list of frequencies (Hz) of length
   *  \p count.
   *  \param direction Direction of arrival (ITRF, m).
   *  \param freq0 %Station beam former reference frequency (Hz).
   *  \param station0 %Station beam former reference direction (ITRF, m).
   *  \param tile0 Tile beam former reference direction (ITRF, m).
   *  \param buffer Output iterator with room for \p count instances of type
   *  ::aocommon::MC2x2.
   *  \param rotate Boolean deciding if parallactic rotation should be applied.
   *  \param ncp Pre-computed NCP value for the given time. Only used when
   *  rotate is true.
   *
   *  \see response(double time, double freq, const vector3r_t &direction,
   *  double freq0, const vector3r_t &station0, const vector3r_t &tile0) const
   */
  template <typename T, typename U>
  void Response(unsigned int count, double time, T freq,
                const vector3r_t& direction, double freq0,
                const vector3r_t& station0, const vector3r_t& tile0, U buffer,
                const bool rotate, const vector3r_t& ncp) const;

  /*!
   *  \brief Convenience method to compute the array factor of the station for
   *  a list of frequencies, and a fixed reference frequency.
   *
   *  \param count Number of frequencies.
   *  \param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   *  \param freq Input iterator for a list of frequencies (Hz) of length
   *  \p count.
   *  \param direction Direction of arrival (ITRF, m).
   *  \param freq0 %Station beam former reference frequency (Hz).
   *  \param station0 %Station beam former reference direction (ITRF, m).
   *  \param tile0 Tile beam former reference direction (ITRF, m).
   *  \param buffer Output iterator with room for \p count instances of type
   *  ::aocommon::MC2x2.
   *
   *  \see ArrayFactor(double time, double freq, const vector3r_t &direction,
   *  double freq0, const vector3r_t &station0, const vector3r_t &tile0) const
   */
  template <typename T, typename U>
  void ArrayFactor(unsigned int count, double time, T freq,
                   const vector3r_t& direction, double freq0,
                   const vector3r_t& station0, const vector3r_t& tile0,
                   U buffer) const;

  /*!
   *  \brief Convenience method to compute the response of the station for a
   *  list of (frequency, reference frequency) pairs.
   *
   *  \param count Number of frequencies.
   *  \param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   *  \param freq Input iterator for a list of frequencies (Hz) of length
   *  \p count.
   *  \param direction Direction of arrival (ITRF, m).
   *  \param freq0 Input iterator for a list of %Station beam former reference
   *  frequencies (Hz) of length \p count.
   *  \param station0 %Station beam former reference direction (ITRF, m).
   *  \param tile0 Tile beam former reference direction (ITRF, m).
   *  \param buffer Output iterator with room for \p count instances of type
   *  ::aocommon::MC2x2.
   *  \param rotate Boolean deciding if paralactic rotation should be applied.
   *  \param ncp Pre-computed NCP value for the given time. Only used when
   *  rotate is true.
   *
   *  \see response(double time, double freq, const vector3r_t &direction,
   *  double freq0, const vector3r_t &station0, const vector3r_t &tile0) const
   */
  template <typename T, typename U>
  void Response(unsigned int count, double time, T freq,
                const vector3r_t& direction, T freq0,
                const vector3r_t& station0, const vector3r_t& tile0, U buffer,
                const bool rotate, const vector3r_t& ncp) const;

  /*!
   *  \brief Convenience method to compute the array factor of the station for
   *  list of (frequency, reference frequency) pairs.
   *
   *  \param count Number of frequencies.
   *  \param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   *  \param freq Input iterator for a list of frequencies (Hz) of length
   *  \p count.
   *  \param direction Direction of arrival (ITRF, m).
   *  \param freq0 %Station beam former reference frequency (Hz).
   *  \param station0 %Station beam former reference direction (ITRF, m).
   *  \param tile0 Tile beam former reference direction (ITRF, m).
   *  \param rotate Boolean deciding if paralactic rotation should be applied.
   *  \param buffer Output iterator with room for \p count instances of type
   *  ::aocommon::MC2x2.
   *
   *  \see ArrayFactor(double time, double freq, const vector3r_t &direction,
   *  double freq0, const vector3r_t &station0, const vector3r_t &tile0) const
   */
  template <typename T, typename U>
  void ArrayFactor(unsigned int count, double time, T freq,
                   const vector3r_t& direction, T freq0,
                   const vector3r_t& station0, const vector3r_t& tile0,
                   U buffer) const;

  // @}

  //! Returns a pointer to the ElementResponse class
  std::shared_ptr<const ElementResponse> GetElementResponse() const {
    return element_response_;
  }

  /**
   * @brief Compute the Jones matrix for the element response
   *
   * @param result Output pointer for the Jones matrix for the element response.
   * @param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   * @param freq Frequency of the plane wave (Hz).
   * @param direction Direction of arrival. If is_local is true: (ENU, m) else
   * direction vector in global coord system is assumed.
   * @param is_local Use local east-north-up system (true) or global coordinate
   * system (false).
   * @param id Element id
   * @param rotate Boolean deciding if paralactic rotation should be applied.
   * @param ncp Pre-computed NCP value for the given time. Only used when
   * rotate is true.
   */
  void ComputeElementResponse(aocommon::MC2x2* result, double time,
                              std::span<const double> freqs,
                              const vector3r_t& direction, size_t id,
                              bool is_local, bool rotate,
                              const vector3r_t& ncp) const;

  /**
   * @brief Compute the Jones matrix for the element response
   *
   * @param result Output pointer for the Jones matrix for the element response.
   * @param time Time, modified Julian date, UTC, in seconds (MJD(UTC), s).
   * @param freq Frequencies of the plane wave (Hz).
   * @param direction Direction of arrival. If is_local is true: (ENU, m) else
   * direction vector in global coord system is assumed.
   * @param is_local Use local east-north-up system (true) or global coordinate
   * system (false).
   * @param rotate Boolean deciding if paralactic rotation should be applied.
   * @param ncp Pre-computed NCP value for the given time. Only used when
   * rotate is true.
   */
  void ComputeElementResponse(aocommon::MC2x2* result, double time,
                              std::span<const double> freqs,
                              const vector3r_t& direction, bool is_local,
                              bool rotate, const vector3r_t& ncp) const;

  /** Specialized implementation of response function. */
  void Response(aocommon::MC2x2* result, double time,
                std::span<const double> freqs,
                const vector3r_t& direction) const {
    antenna_->Response(result, *element_response_, time, freqs, direction);
  }

  /** Set the antenna. It is usually a BeamFormer but can also be an Element. */
  void SetAntenna(std::unique_ptr<Antenna> antenna);
  const Antenna& GetAntenna() const { return *antenna_; }

  /**
   * Compute the NCP vector for the given time. This vector should be passed
   * to Response and ComputeElementResponse when the rotate option is true.
   * This way the NCP vector is only computed once for a given time,
   * instead of in each Response and ComputeElementResponse call.
   */
  static vector3r_t Ncp(double time);

 private:
  std::string name_;
  vector3r_t position_;
  vector3r_t phase_reference_;
  std::shared_ptr<const ElementResponse> element_response_;
  /** Element for use in ComputeElementResponse. */
  std::unique_ptr<Element> element_;
  bool all_elements_have_equal_transformations_;
  /** Top-level Antenna object, usually a BeamFormer. */
  std::unique_ptr<Antenna> antenna_;
};

// ------------------------------------------------------------------------- //
// - Implementation: Station                                               - //
// ------------------------------------------------------------------------- //

template <typename T, typename U>
void Station::Response(unsigned int count, double time, T freq,
                       const vector3r_t& direction, double freq0,
                       const vector3r_t& station0, const vector3r_t& tile0,
                       U buffer, const bool rotate,
                       const vector3r_t& ncp) const {
  for (unsigned int i = 0; i < count; ++i) {
    *buffer++ =
        Response(time, *freq++, direction, freq0, station0, tile0, rotate, ncp);
  }
}

template <typename T, typename U>
void Station::ArrayFactor(unsigned int count, double time, T freq,
                          const vector3r_t& direction, double freq0,
                          const vector3r_t& station0, const vector3r_t& tile0,
                          U buffer) const {
  for (unsigned int i = 0; i < count; ++i) {
    *buffer++ = ArrayFactor(time, *freq++, direction, freq0, station0, tile0);
  }
}

template <typename T, typename U>
void Station::Response(unsigned int count, double time, T freq,
                       const vector3r_t& direction, T freq0,
                       const vector3r_t& station0, const vector3r_t& tile0,
                       U buffer, const bool rotate,
                       const vector3r_t& ncp) const {
  for (unsigned int i = 0; i < count; ++i) {
    *buffer++ = Response(time, *freq++, direction, *freq0++, station0, tile0,
                         rotate, ncp);
  }
}

template <typename T, typename U>
void Station::ArrayFactor(unsigned int count, double time, T freq,
                          const vector3r_t& direction, T freq0,
                          const vector3r_t& station0, const vector3r_t& tile0,
                          U buffer) const {
  for (unsigned int i = 0; i < count; ++i) {
    *buffer++ =
        ArrayFactor(time, *freq++, direction, *freq0++, station0, tile0);
  }
}
}  // namespace everybeam
#endif
