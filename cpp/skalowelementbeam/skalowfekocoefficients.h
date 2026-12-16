// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef SKA_LOW_FEKO_COEFFICIENTS_H_
#define SKA_LOW_FEKO_COEFFICIENTS_H_

#include "../elementresponse.h"

#include <mutex>

#include <xtensor/containers/xtensor.hpp>
#include <H5Cpp.h>

namespace everybeam {

// This class is visible for testing purposes. Unlike the main EveryBeam
// library, we don't build a 'test' version of the skalowelementbeam library.
class EVERYBEAM_VISIBLE SkaLowFekoCoefficients {
 public:
  SkaLowFekoCoefficients(const std::string& path);

  size_t GetLMax() const { return l_max_; }

  /// Reads the coefficients for a given element id.
  xt::xtensor<std::complex<double>, 2> ReadCoefficients(size_t element_id,
                                                        size_t l_max) const;

 private:
  void ReadLMax();

  H5::H5File h5_file_;
  size_t l_max_;
  mutable std::mutex mutex_;  // Protects h5_file_ if HDF5 is not thread-safe
};
}  // namespace everybeam
#endif  // SKA_LOW_FEKO_COEFFICIENTS_H_
