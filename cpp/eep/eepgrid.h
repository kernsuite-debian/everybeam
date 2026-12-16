// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_EEP_GRID_H_
#define EVERYBEAM_EEP_GRID_H_

#include <xtensor/containers/xtensor.hpp>

#include <aocommon/matrix2x2.h>

// Use a forward declaration, since EepGrid only uses H5::Group internally.
namespace H5 {
class Group;
}

namespace everybeam {

class EepGrid {
 public:
  EepGrid(const std::string& filename);

  /** @return the stored phi values (mainly for testing purposes) */
  const std::vector<double>& Phis() const { return phis_; }
  /** @return the stored theta values (mainly for testing purposes) */
  const std::vector<double>& Thetas() const { return thetas_; }
  /** @return the stored frequency values (mainly for testing purposes) */
  const std::vector<double>& Frequencies() const { return frequencies_; }
  /** @return the stored grid (mainly for testing purposes) */
  const xt::xtensor<aocommon::MC2x2, 3>& Grid() const { return grid_; }

  /**
   * Look up the index for the given phi, theta, and frequency values
   * in the saved grid and linearly interpolate between the
   * closest grid values.
   */
  aocommon::MC2x2 Interpolate(double phi, double theta, double frequency) const;

 private:
  /// Read the grid from the given HDF5 group (part of constructor).
  void ReadGrid(const H5::Group& group);

  /// Phi values for the values in grid_.
  std::vector<double> phis_;
  /// Theta values for the values in grid_.
  std::vector<double> thetas_;
  /// Frequencies for the values in grid_.
  std::vector<double> frequencies_;

  /// Dimensions: Phi x Theta x Frequency
  xt::xtensor<aocommon::MC2x2, 3> grid_;
};

}  // namespace everybeam

#endif  // EVERYBEAM_EEP_GRID_H_
