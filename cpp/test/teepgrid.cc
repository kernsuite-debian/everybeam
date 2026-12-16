// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "../eep/eepgrid.h"

#include <boost/test/unit_test.hpp>
#include <boost/test/data/test_case.hpp>

#include <H5Cpp.h>

namespace {

// Creates a simple EEP grid file with two phi, theta and frequency values.
struct SimpleEepFixture {
  SimpleEepFixture() {
    H5::H5File h5file(kFilename, H5F_ACC_TRUNC);

    H5::Group eep_group = h5file.createGroup("averageEEP");

    H5::DataSpace vector_dataspace(1, &kVectorSize);

    H5::DataSet phi_dataset = eep_group.createDataSet(
        "Phi", H5::PredType::NATIVE_DOUBLE, vector_dataspace);
    phi_dataset.write(kPhis.data(), H5::PredType::NATIVE_DOUBLE);

    H5::DataSet theta_dataset = eep_group.createDataSet(
        "Theta", H5::PredType::NATIVE_DOUBLE, vector_dataspace);
    theta_dataset.write(kThetas.data(), H5::PredType::NATIVE_DOUBLE);

    H5::DataSet frequency_dataset = eep_group.createDataSet(
        "Freq", H5::PredType::NATIVE_DOUBLE, vector_dataspace);
    frequency_dataset.write(kFrequencies.data(), H5::PredType::NATIVE_DOUBLE);

    grid.resize(kGridDimensions);
    for (std::size_t i = 0; i < kVectorSize; ++i) {
      for (std::size_t j = 0; j < kVectorSize; ++j) {
        for (std::size_t k = 0; k < kVectorSize; ++k) {
          for (std::size_t l = 0; l < 4; ++l) {
            for (std::size_t m = 0; m < 2; ++m) {
              grid(i, j, k, l, m) = (i + 1) * kPhiFactor +
                                    (j + 1) * kThetaFactor +
                                    (k + 1) * kFrequencyFactor +
                                    (l + 1) * kCorrelationFactor + (m + 1);
            }
          }
        }
      }
    }

    H5::DataSpace grid_dataspace(kGridDimensions.size(),
                                 kGridDimensions.data());
    H5::DataSet grid_dataset = eep_group.createDataSet(
        "averageEEP", H5::PredType::NATIVE_DOUBLE, grid_dataspace);
    grid_dataset.write(grid.data(), H5::PredType::NATIVE_DOUBLE);
  }

  static const std::string kFilename;
  static constexpr hsize_t kVectorSize = 2;
  static constexpr std::array<double, kVectorSize> kPhis{0.0, 1.0};
  static constexpr std::array<double, kVectorSize> kThetas{-2.0, -1.0};
  static constexpr std::array<double, kVectorSize> kFrequencies{1.0e6, 2.0e6};
  static constexpr std::array<hsize_t, 5> kGridDimensions{
      kVectorSize, kVectorSize, kVectorSize, 4, 2};

  // Multiplication factors for the grid values.
  static constexpr double kPhiFactor = 20000.0;
  static constexpr double kThetaFactor = 2000.0;
  static constexpr double kFrequencyFactor = 200.0;
  static constexpr double kCorrelationFactor = 10.0;

  xt::xtensor<double, 5> grid;
};

const std::string SimpleEepFixture::kFilename = "test-eep-simple.h5";

}  // namespace

BOOST_AUTO_TEST_SUITE(eepgrid)

BOOST_FIXTURE_TEST_CASE(read_simple, SimpleEepFixture) {
  const everybeam::EepGrid eep(kFilename);

  BOOST_CHECK_EQUAL_COLLECTIONS(eep.Phis().begin(), eep.Phis().end(),
                                kPhis.begin(), kPhis.end());
  BOOST_CHECK_EQUAL_COLLECTIONS(eep.Thetas().begin(), eep.Thetas().end(),
                                kThetas.begin(), kThetas.end());
  BOOST_CHECK_EQUAL_COLLECTIONS(eep.Frequencies().begin(),
                                eep.Frequencies().end(), kFrequencies.begin(),
                                kFrequencies.end());

  BOOST_TEST_REQUIRE(eep.Grid().shape()[0] == kVectorSize);
  BOOST_TEST_REQUIRE(eep.Grid().shape()[1] == kVectorSize);
  BOOST_TEST_REQUIRE(eep.Grid().shape()[2] == kVectorSize);
  for (std::size_t i = 0; i < kVectorSize; ++i) {
    for (std::size_t j = 0; j < kVectorSize; ++j) {
      for (std::size_t k = 0; k < kVectorSize; ++k) {
        for (std::size_t l = 0; l < 4; ++l) {
          BOOST_TEST(eep.Grid()(i, j, k).Get(l).real() == grid(i, j, k, l, 0));
          BOOST_TEST(eep.Grid()(i, j, k).Get(l).imag() == grid(i, j, k, l, 1));
        }
      }
    }
  }
}

BOOST_DATA_TEST_CASE_F(SimpleEepFixture, read_2d_vectors,
                       boost::unit_test::data::make({false, true}), n_by_1) {
  // Test reading a file with 2-D N x 1 or 1 x N vectors instead of 1-D vectors.

  // Update the vectors in the test file so they are two dimensional.
  {
    H5::H5File h5file(kFilename, H5F_ACC_RDWR);
    H5::Group group = h5file.openGroup("averageEEP");

    group.unlink("Phi");
    group.unlink("Theta");
    group.unlink("Freq");

    const std::array<hsize_t, 2> dimensions{n_by_1 ? kVectorSize : 1,
                                            n_by_1 ? 1 : kVectorSize};
    const H5::DataSpace dataspace(2, dimensions.data());

    H5::DataSet phi_dataset =
        group.createDataSet("Phi", H5::PredType::NATIVE_DOUBLE, dataspace);
    H5::DataSet theta_dataset =
        group.createDataSet("Theta", H5::PredType::NATIVE_DOUBLE, dataspace);
    H5::DataSet freq_dataset =
        group.createDataSet("Freq", H5::PredType::NATIVE_DOUBLE, dataspace);

    phi_dataset.write(kPhis.data(), H5::PredType::NATIVE_DOUBLE);
    theta_dataset.write(kThetas.data(), H5::PredType::NATIVE_DOUBLE);
    freq_dataset.write(kFrequencies.data(), H5::PredType::NATIVE_DOUBLE);
  }

  const everybeam::EepGrid eep(kFilename);
  BOOST_CHECK_EQUAL_COLLECTIONS(eep.Phis().begin(), eep.Phis().end(),
                                kPhis.begin(), kPhis.end());
  BOOST_CHECK_EQUAL_COLLECTIONS(eep.Thetas().begin(), eep.Thetas().end(),
                                kThetas.begin(), kThetas.end());
  BOOST_CHECK_EQUAL_COLLECTIONS(eep.Frequencies().begin(),
                                eep.Frequencies().end(), kFrequencies.begin(),
                                kFrequencies.end());
}

BOOST_AUTO_TEST_CASE(read_nonexistent_file) {
  H5::Exception::dontPrint();
  const std::string filename = "nonexistent-file.h5";
  BOOST_CHECK_EXCEPTION(
      everybeam::EepGrid eep(filename), std::invalid_argument,
      [&](const std::invalid_argument& e) {
        return std::string(e.what()).starts_with("File not found");
      });
}

BOOST_DATA_TEST_CASE_F(SimpleEepFixture, read_missing_dataset,
                       boost::unit_test::data::make({"Phi", "Theta", "Freq",
                                                     "averageEEP"}),
                       dataset_name) {
  {
    H5::H5File h5file(kFilename, H5F_ACC_RDWR);
    H5::Group group = h5file.openGroup("averageEEP");
    group.unlink(dataset_name);
  }

  H5::Exception::dontPrint();
  const std::string expected_error_message =
      std::string("Dataset '") + dataset_name + "' not found";
  BOOST_CHECK_EXCEPTION(
      everybeam::EepGrid eep(kFilename), std::invalid_argument,
      [&](const std::invalid_argument& e) {
        return std::string(e.what()).starts_with(expected_error_message);
      });
}

BOOST_DATA_TEST_CASE_F(SimpleEepFixture, read_size_mismatch,
                       boost::unit_test::data::make({0, 1, 2, 3, 4}),
                       invalid_dimension_index) {
  {
    H5::H5File h5file(kFilename, H5F_ACC_RDWR);
    H5::Group group = h5file.openGroup("averageEEP");

    // Replace the averageEEP dataset by a larger one, which is thus invalid.
    group.unlink("averageEEP");

    std::array<hsize_t, 5> dimensions = kGridDimensions;
    dimensions[invalid_dimension_index] += 1;

    H5::DataSpace dataspace(dimensions.size(), dimensions.data());
    H5::DataSet dataset = group.createDataSet(
        "averageEEP", H5::PredType::NATIVE_DOUBLE, dataspace);
  }

  H5::Exception::dontPrint();
  BOOST_CHECK_EXCEPTION(everybeam::EepGrid eep(kFilename),
                        std::invalid_argument,
                        [](const std::invalid_argument& e) {
                          return std::string(e.what()).starts_with(
                              "EEP: Invalid grid dimensions");
                        });
}

BOOST_DATA_TEST_CASE_F(SimpleEepFixture, read_invalid_type,
                       boost::unit_test::data::make({"Phi", "Theta", "Freq",
                                                     "averageEEP"}),
                       dataset_name) {
  {
    H5::H5File h5file(kFilename, H5F_ACC_RDWR);
    H5::Group group = h5file.openGroup("averageEEP");

    // Replace the dataset by one with a float type, which is thus invalid.
    H5::DataSet dataset = group.openDataSet(dataset_name);
    const int n_dimensions = dataset.getSpace().getSimpleExtentNdims();
    std::vector<hsize_t> dimensions(n_dimensions);
    dataset.getSpace().getSimpleExtentDims(dimensions.data(), nullptr);

    group.unlink(dataset_name);

    dataset =
        group.createDataSet(dataset_name, H5::PredType::NATIVE_FLOAT,
                            H5::DataSpace(n_dimensions, dimensions.data()));
  }

  H5::Exception::dontPrint();
  BOOST_CHECK_EXCEPTION(
      everybeam::EepGrid eep(kFilename), std::invalid_argument,
      [](const std::invalid_argument& e) {
        return std::string(e.what()).starts_with("EEP: Unsupported data type");
      });
}

BOOST_DATA_TEST_CASE_F(SimpleEepFixture, read_invalid_order,
                       boost::unit_test::data::make({"Phi", "Theta", "Freq"}),
                       dataset_name) {
  {
    H5::H5File h5file(kFilename, H5F_ACC_RDWR);
    H5::Group group = h5file.openGroup("averageEEP");

    // Put the values in the dataset in reversed order.
    H5::DataSet dataset = group.openDataSet(dataset_name);
    std::array<double, kVectorSize> values;
    dataset.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    std::swap(values[0], values[1]);
    dataset.write(values.data(), H5::PredType::NATIVE_DOUBLE);
  }

  H5::Exception::dontPrint();
  const std::string expected_error_message =
      std::string("EEP: Values in dataset '/averageEEP/") + dataset_name +
      "' are not sorted in ascending order.";
  BOOST_CHECK_EXCEPTION(
      everybeam::EepGrid eep(kFilename), std::invalid_argument,
      [&expected_error_message](const std::invalid_argument& e) {
        return e.what() == expected_error_message;
      });
}

BOOST_DATA_TEST_CASE_F(SimpleEepFixture, read_too_few_values,
                       boost::unit_test::data::make({"Phi", "Theta", "Freq"}),
                       dataset_name) {
  {
    H5::H5File h5file(kFilename, H5F_ACC_RDWR);
    H5::Group group = h5file.openGroup("averageEEP");

    // Replace the dataset by one with only one value, which is thus invalid.
    group.unlink(dataset_name);

    const std::array<hsize_t, 1> dimensions{1};
    H5::DataSpace dataspace(1, dimensions.data());
    H5::DataSet dataset = group.createDataSet(
        dataset_name, H5::PredType::NATIVE_DOUBLE, dataspace);
    double value = 42.0;
    dataset.write(&value, H5::PredType::NATIVE_DOUBLE);
  }

  H5::Exception::dontPrint();
  const std::string expected_error_message =
      std::string("EEP: Dataset '/averageEEP/") + dataset_name +
      "' must contain at least two values.";
  BOOST_CHECK_EXCEPTION(
      everybeam::EepGrid eep(kFilename), std::invalid_argument,
      [&expected_error_message](const std::invalid_argument& e) {
        return e.what() == expected_error_message;
      });
}

BOOST_FIXTURE_TEST_CASE(interpolate_center, SimpleEepFixture) {
  const everybeam::EepGrid eep(kFilename);

  const double phi = (kPhis[0] + kPhis[1]) / 2.0;
  const double negative_phi = phi - 2 * M_PI;  // Test negative phi value.
  const double theta = (kThetas[0] + kThetas[1]) / 2.0;
  const double frequency = (kFrequencies[0] + kFrequencies[1]) / 2.0;

  const aocommon::MC2x2 result_1 = eep.Interpolate(phi, theta, frequency);
  const aocommon::MC2x2 result_2 =
      eep.Interpolate(negative_phi, theta, frequency);
  for (std::size_t i = 0; i < 4; ++i) {
    const double kBaseExpectedValue =
        // The base expected value is the average of the four corner values.
        (1 * kPhiFactor + 2 * kPhiFactor) / 2.0 +
        (1 * kThetaFactor + 2 * kThetaFactor) / 2.0 +
        (1 * kFrequencyFactor + 2 * kFrequencyFactor) / 2.0 +
        // Add a seperate value for each colleration.
        (i + 1) * kCorrelationFactor;

    // Add 1 and 2 for the real and imaginary parts.
    BOOST_CHECK_CLOSE(result_1.Get(i).real(), kBaseExpectedValue + 1, 1.0e-7);
    BOOST_CHECK_CLOSE(result_1.Get(i).imag(), kBaseExpectedValue + 2, 1.0e-7);
    BOOST_CHECK_CLOSE(result_2.Get(i).real(), kBaseExpectedValue + 1, 1.0e-7);
    BOOST_CHECK_CLOSE(result_2.Get(i).imag(), kBaseExpectedValue + 2, 1.0e-7);
  }
}

BOOST_FIXTURE_TEST_CASE(interpolate_boundaries, SimpleEepFixture) {
  const everybeam::EepGrid eep(kFilename);

  for (std::size_t i = 0; i < kVectorSize; ++i) {
    for (std::size_t j = 0; j < kVectorSize; ++j) {
      for (std::size_t k = 0; k < kVectorSize; ++k) {
        const aocommon::MC2x2 result =
            eep.Interpolate(kPhis[i], kThetas[j], kFrequencies[k]);
        for (std::size_t l = 0; l < 4; ++l) {
          BOOST_CHECK_CLOSE(result.Get(l).real(), grid(i, j, k, l, 0), 1.0e-7);
          BOOST_CHECK_CLOSE(result.Get(l).imag(), grid(i, j, k, l, 1), 1.0e-7);
        }
      }
    }
  }
}

BOOST_FIXTURE_TEST_CASE(interpolate_out_of_range, SimpleEepFixture) {
  const everybeam::EepGrid eep(kFilename);

  H5::Exception::dontPrint();

  BOOST_CHECK_THROW(eep.Interpolate(kPhis.front() - 0.1, kThetas.front(),
                                    kFrequencies.front()),
                    std::out_of_range);
  BOOST_CHECK_THROW(eep.Interpolate(kPhis.back() + 0.1, kThetas.front(),
                                    kFrequencies.front()),
                    std::out_of_range);

  BOOST_CHECK_THROW(eep.Interpolate(kPhis.front(), kThetas.front() - 0.1,
                                    kFrequencies.front()),
                    std::out_of_range);
  BOOST_CHECK_THROW(eep.Interpolate(kPhis.front(), kThetas.back() + 0.1,
                                    kFrequencies.front()),
                    std::out_of_range);

  BOOST_CHECK_THROW(eep.Interpolate(kPhis.front(), kThetas.front(),
                                    kFrequencies.front() - 0.1),
                    std::out_of_range);
  BOOST_CHECK_THROW(eep.Interpolate(kPhis.front(), kThetas.front(),
                                    kFrequencies.back() + 0.1),
                    std::out_of_range);
}

BOOST_AUTO_TEST_SUITE_END()
