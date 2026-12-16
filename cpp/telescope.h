// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_TELESCOPE_H_
#define EVERYBEAM_TELESCOPE_H_

#include <memory>
#include <utility>
#include <vector>
#include "common/directionlist.h"
#include "stationnode.h"
#include "elementmodel/elementmodel.h"
#include "telescope/telescope.h"

namespace everybeam {
class EVERYBEAM_PUBLIC_API Telescope {
 public:
  explicit Telescope(std::unique_ptr<telescope::Telescope> telescope)
      : old_telescope_(std::move(telescope)) {}

  explicit Telescope(
      StationNode& station_tree,
      const std::vector<std::pair<double, double>>& field_directions,
      std::unique_ptr<elementmodel::ElementModel> element_model)
      : element_model_(std::move(element_model)),
        station_tree_(station_tree),
        field_directions_(field_directions) {}

  explicit Telescope(
      StationNode& station_tree,
      const std::vector<std::pair<double, double>>& field_directions,
      std::unique_ptr<elementmodel::ElementModel> element_model,
      double subband_frequency, const Options& options)
      : Telescope(station_tree, field_directions, std::move(element_model)) {
    subband_frequency_ = subband_frequency;
    options_ = options;
  }
  /**
   * @brief Gets the old telescope object.
   *
   * @return A non-owning pointer to the old telescope, or nullptr if a new
   * telescope is loaded.
   */
  telescope::Telescope* GetOldTelescope() const { return old_telescope_.get(); }
  const elementmodel::ElementModel& GetElementModel() const {
    return *element_model_;
  }
  const common::DirectionList& GetFieldDirections() const {
    return field_directions_;
  }
  const StationNode& GetStationTree() const { return station_tree_; }
  const Options& GetOptions() const { return options_; }
  double GetSubbandFrequency() const { return subband_frequency_; }

  bool IsHomogeneous() const;
  size_t GetNrStations() const;
  const std::string& GetStationName(size_t station_id) const;

 private:
  std::unique_ptr<telescope::Telescope> old_telescope_;

  std::unique_ptr<elementmodel::ElementModel> element_model_;
  StationNode station_tree_;  /// Station tree root. Its children represent the
                              /// stations.
  common::DirectionList field_directions_;

  Options options_;
  double subband_frequency_;
};
}  // namespace everybeam

#endif  // EVERYBEAM_TELESCOPE_H_
