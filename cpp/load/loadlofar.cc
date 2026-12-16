// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "loadlofar.h"

#include <aocommon/banddata.h>

#include "telescope.h"
#include "common/mathutils.h"
#include "elementmodel/dipoleelementmodel.h"
#include "hamaker/hamakerelementresponse.h"
#include "common/casautils.h"

namespace {
using namespace everybeam;
vector3r_t TransformToFieldCoordinates(
    const vector3r_t& position, const StationCoordinateSystem::Axes& axes) {
  return {dot(position, axes.p), dot(position, axes.q), dot(position, axes.r)};
}

vector3r_t ReadStationPhaseReference(const casacore::Table& table,
                                     unsigned int id) {
  vector3r_t phase_reference = {0.0, 0.0, 0.0};
  const std::string column_name("LOFAR_PHASE_REFERENCE");
  if (common::HasColumn(table, column_name)) {
    casacore::ScalarMeasColumn<casacore::MPosition> c_reference(table,
                                                                column_name);
    casacore::MPosition m_reference = casacore::MPosition::Convert(
        c_reference(id), casacore::MPosition::ITRF)();
    casacore::MVPosition mv_reference = m_reference.getValue();
    phase_reference = {mv_reference(0), mv_reference(1), mv_reference(2)};
  }
  return phase_reference;
}

void ReadAntennaFieldLofar(StationNode& antenna, const casacore::Table& table,
                           unsigned int id) {
  casacore::ScalarColumn<casacore::String> column_name(table, "NAME");
  casacore::ArrayQuantColumn<double> column_offset(table, "ELEMENT_OFFSET",
                                                   "m");
  casacore::ArrayColumn<bool> column_flag(table, "ELEMENT_FLAG");

  const std::string name = column_name(id);

  // Read element offsets and flags.
  casacore::Matrix<casacore::Quantity> aips_offset = column_offset(id);
  if (!aips_offset.shape().isEqual(
          casacore::IPosition(2, 3, aips_offset.ncolumn()))) {
    throw std::runtime_error(
        "EveryBeam: aips_offset shape mismatch in input table.");
  }

  const casacore::Matrix<bool> aips_flag = column_flag(id);
  if (!aips_flag.shape().isEqual(
          casacore::IPosition(2, 2, aips_offset.ncolumn()))) {
    throw std::runtime_error(
        "EveryBeam: aips_flag shape mismatch in input table.");
  }

  if (name != "LBA")
    throw std::runtime_error("EveryBeam: Only LBA is currently supported.");

  // Set element positions.
  for (size_t i = 0; i < aips_offset.ncolumn(); ++i) {
    vector3r_t element_position = {aips_offset(0, i).getValue(),
                                   aips_offset(1, i).getValue(),
                                   aips_offset(2, i).getValue()};
    element_position = TransformToFieldCoordinates(
        element_position, antenna.GetCoordinateSystem().axes);
    antenna.AddChild(element_position, !aips_flag(0, i), !aips_flag(0, i));
  }
}
StationNode ReadSingleStation(const casacore::MeasurementSet& ms,
                              unsigned int id) {
  casacore::ROMSAntennaColumns antenna(ms.antenna());
  assert(antenna.nrow() > id);
  if (antenna.flagRow()(id)) {
    throw std::runtime_error(
        "EveryBeam: Antenna row is flagged in measurement set.");
  }

  casacore::Table tab_field = common::GetSubTable(ms, "LOFAR_ANTENNA_FIELD");
  tab_field = tab_field(tab_field.col("ANTENNA_ID") == id);

  const StationCoordinateSystem coordinate_system =
      common::ReadCoordinateSystem(tab_field, 0);

  StationNode output(coordinate_system, antenna.name()(id));

  for (size_t i = 0; i < tab_field.nrow(); ++i) {
    ReadAntennaFieldLofar(output, tab_field, i);
  }
  return output;
}
}  // namespace

namespace everybeam::load {

constexpr double kLofarAntennaOffset = M_PI_4 * 3;

std::unique_ptr<Telescope> LoadLofar(const casacore::MeasurementSet& ms,
                                     const Options& options) {
  if (options.element_response_model != ElementResponseModel::kHamaker) {
    throw std::runtime_error("EveryBeam: Only Hamaker is currently supported.");
  }
  const size_t num_stations = ms.antenna().nrow();

  StationNode station_tree;

  for (size_t i = 0; i < num_stations; ++i) {
    station_tree.AddChild(ReadSingleStation(ms, i),
                          ReadStationPhaseReference(ms.antenna(), i));
  }

  const std::vector<std::pair<double, double>> field_directions =
      common::ReadDelayDirections(ms.field(), ms.antenna());
  // A LOFAR subband frequency only makes sense while the measurement set has
  // not been averaged yet. Therefore, the MS doesn't have BDA applied, so we
  // can safely use the first data_desc_id in the MS for calculating it:
  constexpr size_t data_desc_id = 0;
  aocommon::BandData band(ms.spectralWindow(), data_desc_id);
  const double subband_frequency = band.ReferenceFrequency();
  return std::make_unique<Telescope>(
      station_tree, field_directions,
      std::make_unique<elementmodel::DipoleElementModel>(
          std::make_unique<HamakerElementResponse>("LBA"),
          (kLofarAntennaOffset)),
      subband_frequency, options);
}
}  // namespace everybeam::load
