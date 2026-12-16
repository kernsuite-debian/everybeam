// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "dishresponse.h"

#include "../circularsymmetric/voltagepattern.h"

#include <xtensor/containers/xadapt.hpp>
#include <xtensor/views/xview.hpp>

namespace everybeam::elementmodel {

void CalculateDishResponses(aocommon::MC2x2F* buffer,
                            std::span<const double> angles_rad,
                            std::span<const double> frequencies,
                            const aocommon::UVector<double>& coefficients,
                            double max_radius_arc_min,
                            double reference_frequency) {
  const size_t n_angles = angles_rad.size();
  const size_t n_frequencies = frequencies.size();
  const size_t total_size = n_angles * n_frequencies;

  const std::array shape = {n_angles, n_frequencies};
  xt::xtensor_adaptor x_adaptor =
      xt::adapt(buffer, total_size, xt::no_ownership(), shape);

  for (size_t i = 0; i < frequencies.size(); ++i) {
    circularsymmetric::VoltagePattern vp({frequencies[i]}, max_radius_arc_min);

    vp.EvaluatePolynomial(coefficients, reference_frequency, false);
    std::vector<aocommon::MC2x2Diag> matrices =
        vp.Render(angles_rad, frequencies[i]);

    for (size_t j = 0; j < matrices.size(); ++j) {
      x_adaptor(j, i) = aocommon::MC2x2F(aocommon::MC2x2(matrices[j]));
    }
  }
}

}  // namespace everybeam::elementmodel
