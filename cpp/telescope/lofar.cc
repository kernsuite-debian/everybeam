// Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "lofar.h"
#include "../griddedresponse/aartfaacgrid.h"
#include "../pointresponse/aartfaacpoint.h"
#include "../common/mathutils.h"
#include "../common/casautils.h"
#include "../beamformeridenticalantennas.h"
#include "../beamformerlofarlba.h"
#include "../msreadutils.h"
#include "../load.h"
#include "phasedarray.h"

#include <aocommon/banddata.h>
#include <cassert>
#include <casacore/measures/TableMeasures/ArrayMeasColumn.h>

using everybeam::Station;
using everybeam::TelescopeType;
using everybeam::ToString;
using everybeam::griddedresponse::AartfaacGrid;
using everybeam::griddedresponse::GriddedResponse;
using everybeam::pointresponse::AartfaacPoint;
using everybeam::pointresponse::PointResponse;

namespace everybeam::telescope {

namespace {

// lofar_antenna_orientation taken from msreadutils.cc
constexpr StationCoordinateSystem::Axes lofar_antenna_orientation = {
    {
        -M_SQRT1_2,
        -M_SQRT1_2,
        0.0,
    },
    {
        M_SQRT1_2,
        -M_SQRT1_2,
        0.0,
    },
    {0.0, 0.0, 1.0},
};

Options SetTelescopeOptions(const TelescopeType telescope_type,
                            const Options& options) {
  Options new_options = options;

  if (telescope_type == TelescopeType::kAARTFAAC) {
    switch (options.element_response_model) {
      case ElementResponseModel::kDefault:
      case ElementResponseModel::kHamaker:
        new_options.element_response_model = ElementResponseModel::kHamakerLba;
        break;
      case ElementResponseModel::kHamakerLba:
      case ElementResponseModel::kLOBES:
        break;
      default:
        throw std::runtime_error(
            "Selected element response model not supported for AARTFAAC");
    }
  } else {
    if (options.element_response_model == ElementResponseModel::kDefault) {
      new_options.element_response_model = ElementResponseModel::kHamaker;
    }
  }
  return new_options;
}

std::shared_ptr<BeamFormerLofarLBA> CreateLbaBeamFormer(
    const StationNode& node) {
  auto beam_former =
      std::make_shared<BeamFormerLofarLBA>(node.GetCoordinateSystem());

  const std::vector<vector3r_t>& positions = node.GetChildPositions();
  for (std::size_t i = 0; i < positions.size(); ++i) {
    StationCoordinateSystem antenna_coordinate_system{
        positions[i], lofar_antenna_orientation};

    auto element = std::make_shared<Element>(antenna_coordinate_system, i);
    element->SetEnabled(node.IsXEnabled(i), node.IsYEnabled(i));
    // Add to beamformer
    beam_former->AddElementPosition(positions[i]);
    beam_former->AddElementEnabled({node.IsXEnabled(i), node.IsYEnabled(i)});
    if (i == 0) {
      beam_former->SetElement(element);
    }
  }

  return beam_former;
}

std::vector<std::unique_ptr<Station>> CreateStations(
    const StationNode& station_tree, const Options& options) {
  const Options lofar_options =
      SetTelescopeOptions(TelescopeType::kLofarTelescope, options);
  const std::size_t n_stations = station_tree.GetChildPositions().size();

  if (station_tree.GetChildren().size() != n_stations) {
    throw std::invalid_argument(
        "Create LOFAR stations: Top level station node should have child "
        "nodes.");
  }

  std::vector<std::unique_ptr<Station>> stations;
  stations.reserve(n_stations);
  for (std::size_t i = 0; i < n_stations; ++i) {
    const StationNode& node = station_tree.GetChildren()[i];
    if (!node.GetChildren().empty()) {
      throw std::invalid_argument("Create LOFAR stations: Station node " +
                                  std::to_string(i) +
                                  " should not have child nodes itself.");
    }

    const vector3r_t& phase_reference = station_tree.GetChildPositions()[i];
    std::unique_ptr<BeamFormer> station_beam_former =
        std::make_unique<BeamFormer>(kIdentityCoordinateSystem,
                                     phase_reference);

    station_beam_former->AddAntenna(CreateLbaBeamFormer(node));

    const std::string& station_name =
        node.GetName().empty() ? "station" + std::to_string(i) : node.GetName();
    auto station = std::make_unique<Station>(
        station_name, station_tree.GetChildPositions()[i], lofar_options);
    station->SetAntenna(std::move(station_beam_former));
    stations.push_back(std::move(station));
  }
  return stations;
}

}  // namespace

LOFAR::LOFAR(const casacore::MeasurementSet& ms, const Options& options)
    : PhasedArray(ms, SetTelescopeOptions(GetTelescopeType(ms), options)) {
  const TelescopeType telescope_type = GetTelescopeType(ms);
  if (telescope_type == TelescopeType::kAARTFAAC) {
    is_aartfaac_ = true;

    const casacore::ScalarColumn<casacore::String> antenna_type_column(
        ms.observation(), everybeam::kAartfaacAntennaTypeName);
    const std::string antenna_type = antenna_type_column(0);

    if (antenna_type != "LBA") {
      throw std::runtime_error(
          "Currently, AARTFAAC is only supported for LBA observations");
    }
  }

  // Following is ms.field() related, first check whether field complies with
  // LOFAR field
  if (ms.field().nrow() != 1) {
    throw std::runtime_error("LOFAR MeasurementSet has multiple fields");
  }

  if (!is_aartfaac_) {
    if (!ms.field().tableDesc().isColumn("LOFAR_TILE_BEAM_DIR")) {
      throw std::runtime_error("LOFAR_TILE_BEAM_DIR column not found");
    }
  }

  // Set PhasedArray properties.
  casacore::ScalarMeasColumn<casacore::MDirection> delay_dir_col(
      ms.field(),
      casacore::MSField::columnName(casacore::MSFieldEnums::DELAY_DIR));
  SetDelayDirection(delay_dir_col(0));

  CalculatePreappliedBeamOptions(ms);

  if (is_aartfaac_) {
    // Just fill with arbitrary value for AARTFAAC
    casacore::ScalarMeasColumn<casacore::MDirection> reference_dir_col(
        ms.field(),
        casacore::MSField::columnName(casacore::MSFieldEnums::REFERENCE_DIR));
    SetTileBeamDirection(reference_dir_col(0));
  } else {
    casacore::ArrayMeasColumn<casacore::MDirection> tile_beam_dir_col(
        ms.field(), "LOFAR_TILE_BEAM_DIR");
    SetTileBeamDirection(*(tile_beam_dir_col(0).data()));
  }
}

LOFAR::LOFAR(const TelescopeType telescope_type,
             const StationNode& station_tree,
             const casacore::MDirection& delay_direction,
             const casacore::MDirection& tile_beam_direction,
             const Options& options)
    : PhasedArray(CreateStations(station_tree, options),
                  SetTelescopeOptions(telescope_type, options)) {
  if (telescope_type == TelescopeType::kAARTFAAC) {
    is_aartfaac_ = true;
  }

  SetDelayDirection(delay_direction);
  SetPreappliedBeamDirection(delay_direction);

  if (is_aartfaac_) {
    // Fill with arbitrary value for AARTFAAC, tile_beam_direction not relevant
    SetTileBeamDirection(delay_direction);
  } else {
    SetTileBeamDirection(tile_beam_direction);
  }
}

std::unique_ptr<GriddedResponse> LOFAR::GetGriddedResponse(
    const aocommon::CoordinateSystem& coordinate_system) const {
  if (is_aartfaac_) {
    return std::make_unique<AartfaacGrid>(*this, coordinate_system);
  } else {
    return PhasedArray::GetGriddedResponse(coordinate_system);
  }
}

std::unique_ptr<PointResponse> LOFAR::GetPointResponse(double time) const {
  if (is_aartfaac_) {
    return std::make_unique<AartfaacPoint>(*this, time);
  } else {
    return PhasedArray::GetPointResponse(time);
  }
}

}  // namespace everybeam::telescope
