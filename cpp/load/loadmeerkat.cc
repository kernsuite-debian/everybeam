// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "loadmeerkat.h"

#include "telescope.h"
#include "elementmodel/meerkatelementmodel.h"
#include "common/casautils.h"

namespace everybeam::load {
std::unique_ptr<Telescope> LoadMeerkat(const casacore::MeasurementSet& ms) {
  const size_t num_stations = ms.antenna().nrow();

  StationNode station_tree;

  for (size_t i = 0; i < num_stations; ++i) {
    station_tree.AddChild(
        StationNode(kIdentityCoordinateSystem, "Dish_" + std::to_string(i)),
        {0, 0, 0});
  }
  const std::vector<std::pair<double, double>> field_directions =
      common::ReadDelayDirections(ms.field(), ms.antenna());

  auto telescope = std::make_unique<Telescope>(
      station_tree, field_directions,
      std::make_unique<elementmodel::MeerKatElementModel>());
  return telescope;
}
}  // namespace everybeam::load
