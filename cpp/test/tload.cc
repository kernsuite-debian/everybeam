// Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "../load.h"

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/ms/MeasurementSets/MSObsColumns.h>
#include <casacore/tables/Tables/SetupNewTab.h>

#include "../common/casautils.h"
#include "../telescope/oskar.h"

using everybeam::ElementResponseModel;

BOOST_AUTO_TEST_SUITE(load)

// https://gitlab.com/ska-telescope/sdp/ska-sdp-spack/-/tree/main/packages/everybeam
// will contain a copy of this test, since it's also a good smoke test.
BOOST_AUTO_TEST_CASE(invalid_observation_name) {
  casacore::TableDesc table_desc = casacore::MS::requiredTableDesc();
  casacore::SetupNewTable new_table("table", table_desc, casacore::Table::New);
  casacore::MeasurementSet ms(new_table);
  ms.createDefaultSubtables(casacore::Table::New);
  casacore::MSObservation& obs = ms.observation();
  casacore::MSObservationColumns obs_col(obs);
  obs.addRow();
  obs_col.telescopeName().put(0, "INVALID_NAME");
  obs.flush();

  const everybeam::Options options;
  BOOST_CHECK_EXCEPTION(
      everybeam::Load(ms, options), std::runtime_error,
      [](const std::runtime_error& e) {
        return std::string(e.what()).find(
                   "telescope type INVALID_NAME is not implemented") !=
               std::string::npos;
      });
}

BOOST_DATA_TEST_CASE(
    create_oskar_telescope,
    boost::unit_test::data::make(ElementResponseModel::kOSKARDipole,
                                 ElementResponseModel::kOSKARSphericalWave,
                                 ElementResponseModel::kOSKARDipoleCos),
    element_response_model) {
  const everybeam::Options options{.element_response_model =
                                       element_response_model};
  const everybeam::StationNode kEmptyStationTree;
  const double kDelayRa = 0.75;
  const double kDelayDec = -0.5;
  const std::vector<std::array<double, 2>> kDelayDirections = {
      {kDelayRa, kDelayDec}};
  const casacore::Vector<double> kDelayDirectionVector =
      everybeam::common::RaDecToDirection(kDelayRa, kDelayDec)
          .getValue()
          .getValue();

  std::unique_ptr<everybeam::telescope::Telescope> telescope =
      everybeam::CreateTelescope(everybeam::TelescopeType::kOSKARTelescope,
                                 options, kEmptyStationTree, kDelayDirections);

  BOOST_CHECK(telescope->GetOptions().element_response_model ==
              element_response_model);
  BOOST_CHECK_EQUAL(telescope->GetNrStations(), 0);

  auto oskar_telescope =
      dynamic_cast<everybeam::telescope::OSKAR*>(telescope.get());
  BOOST_REQUIRE(oskar_telescope);

  const casacore::Vector<double> oskar_delay_direction_vector =
      oskar_telescope->GetDelayDirection().getValue().getValue();
  BOOST_CHECK_EQUAL_COLLECTIONS(
      oskar_delay_direction_vector.begin(), oskar_delay_direction_vector.end(),
      kDelayDirectionVector.begin(), kDelayDirectionVector.end());
}

BOOST_AUTO_TEST_SUITE_END()
