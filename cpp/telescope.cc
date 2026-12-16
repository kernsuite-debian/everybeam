// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "telescope.h"

#include "telescope/dish.h"
#include "telescope/mwa.h"
#include "telescope/phasedarray.h"

namespace everybeam {

bool Telescope::IsHomogeneous() const {
  if (!old_telescope_) {
    return element_model_->IsHomogeneous();
  }
  return old_telescope_->IsHomogeneous();
}
size_t Telescope::GetNrStations() const {
  if (!old_telescope_) {
    return station_tree_.GetChildren().size();
  } else {
    return old_telescope_->GetNrStations();
  }
}

const std::string& Telescope::GetStationName(size_t station_id) const {
  if (station_id >= this->GetNrStations()) {
    throw std::out_of_range("EveryBeam: Station id is out of range");
  }

  if (!old_telescope_) {
    return station_tree_.GetChildren()[station_id].GetName();
  }

  const auto phased_array =
      dynamic_cast<const telescope::PhasedArray*>(old_telescope_.get());

  if (phased_array == nullptr) {
    static const std::string kEmptyString = "";
    return kEmptyString;
  }

  return phased_array->GetStation(station_id).GetName();
}
}  // namespace everybeam