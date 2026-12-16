// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "eepgrid.h"

#include <filesystem>

#include <H5Cpp.h>

#include <aocommon/uvector.h>

#include "h5.h"

namespace {
/// All datasets in the EEP file should contain doubles.
void CheckClass(const H5::DataSet& dataset) {
  const H5::DataType datatype = dataset.getDataType();
  if (!datatype.detectClass(H5T_FLOAT) ||
      datatype.getSize() != sizeof(double)) {
    throw std::invalid_argument("EEP: Unsupported data type for dataset " +
                                dataset.getObjName());
  }
}

template <int N>
std::array<hsize_t, N> GetDimensions(const H5::DataSet& dataset) {
  H5::DataSpace dataspace = dataset.getSpace();

  const int n_dimensions = dataspace.getSimpleExtentNdims();

  if (N == 1 && n_dimensions == 2) {
    // Matlab writes a 1-D vector using a 2-D Nx1 or 1xN shape.
    // -> Ignore the other dimension if it is 1.
    std::array<hsize_t, 2> dimensions;
    dataspace.getSimpleExtentDims(dimensions.data(), nullptr);
    if (dimensions[0] == 1) {
      return {dimensions[1]};
    } else if (dimensions[1] == 1) {
      return {dimensions[0]};
    }
  }

  if (n_dimensions != N) {
    throw std::invalid_argument(
        "EEP: Invalid number of dimensions for dataset " +
        dataset.getObjName() + ": " + std::to_string(n_dimensions));
  }

  std::array<hsize_t, N> dimensions;
  dataspace.getSimpleExtentDims(dimensions.data(), nullptr);
  return dimensions;
}

std::vector<double> ReadVector(const H5::Group& group,
                               const std::string& name) {
  const H5::DataSet dataset = everybeam::h5::OpenDataSet(group, name);
  CheckClass(dataset);

  std::array<hsize_t, 1> dimensions = GetDimensions<1>(dataset);
  if (dimensions[0] < 2) {
    throw std::invalid_argument("EEP: Dataset '" + dataset.getObjName() +
                                "' must contain at least two values.");
  }

  std::vector<double> values(dimensions[0]);
  dataset.read(values.data(), H5::PredType::NATIVE_DOUBLE);

  if (!std::is_sorted(values.begin(), values.end())) {
    throw std::invalid_argument("EEP: Values in dataset '" +
                                dataset.getObjName() +
                                "' are not sorted in ascending order.");
  }

  return values;
}

}  // namespace

namespace everybeam {

EepGrid::EepGrid(const std::string& grid_file) {
  try {
    const H5::H5File h5file = everybeam::h5::OpenFile(grid_file);
    const H5::Group group = everybeam::h5::OpenGroup(h5file, "averageEEP");
    phis_ = ReadVector(group, "Phi");
    thetas_ = ReadVector(group, "Theta");
    frequencies_ = ReadVector(group, "Freq");
    ReadGrid(group);
  } catch (const H5::Exception& exception) {
    throw std::runtime_error("EEP: Error reading grid file '" + grid_file +
                             "': " + exception.getDetailMsg());
  }
}

void EepGrid::ReadGrid(const H5::Group& group) {
  const H5::DataSet dataset = everybeam::h5::OpenDataSet(group, "averageEEP");
  CheckClass(dataset);

  std::array<hsize_t, 5> dimensions = GetDimensions<5>(dataset);

  if (dimensions[0] != phis_.size() || dimensions[1] != thetas_.size() ||
      dimensions[2] != frequencies_.size() || dimensions[3] != 4 ||
      dimensions[4] != 2) {
    throw std::invalid_argument("EEP: Invalid grid dimensions");
  }

  grid_.resize({phis_.size(), thetas_.size(), frequencies_.size()});

  aocommon::UVector<double> buffer(phis_.size() * thetas_.size() *
                                   frequencies_.size() * 4 * 2);
  dataset.read(buffer.data(), H5::PredType::NATIVE_DOUBLE);

  aocommon::MC2x2* grid_ptr = grid_.data();
  const double* buffer_ptr = buffer.data();
  for (size_t i = 0; i < grid_.size(); ++i) {
    *grid_ptr =
        aocommon::MC2x2(std::complex<double>(buffer_ptr[0], buffer_ptr[1]),
                        std::complex<double>(buffer_ptr[2], buffer_ptr[3]),
                        std::complex<double>(buffer_ptr[4], buffer_ptr[5]),
                        std::complex<double>(buffer_ptr[6], buffer_ptr[7]));
    buffer_ptr += 8;
    ++grid_ptr;
  }
}

aocommon::MC2x2 EepGrid::Interpolate(double phi, double theta,
                                     double frequency) const {
  const double original_phi = phi;

  // Map negative phi values to the [0, 2*pi) range.
  if (phi < 0) phi += 2 * M_PI;

  if (phi < phis_.front() || phi > phis_.back()) {
    throw std::out_of_range("Requested phi value " +
                            std::to_string(original_phi) +
                            " is out of range of the EEP grid.");
  }

  if (theta < thetas_.front() || theta > thetas_.back()) {
    throw std::out_of_range("Requested theta value " + std::to_string(theta) +
                            " is out of range of the EEP grid.");
  }

  if (frequency < frequencies_.front() || frequency > frequencies_.back()) {
    throw std::out_of_range("Requested frequency value " +
                            std::to_string(frequency) +
                            " is out of range of the EEP grid.");
  }

  auto phi_it = std::lower_bound(phis_.begin(), phis_.end(), phi);
  auto theta_it = std::lower_bound(thetas_.begin(), thetas_.end(), theta);
  auto frequency_it =
      std::lower_bound(frequencies_.begin(), frequencies_.end(), frequency);

  // Ensure that the iterators point to the lower value, and that iterator + 1
  // is valid (corner case when the value equals the first value).
  if (phi_it != phis_.begin()) --phi_it;
  if (theta_it != thetas_.begin()) --theta_it;
  if (frequency_it != frequencies_.begin()) --frequency_it;

  const double phi_low = *phi_it;
  const double theta_low = *theta_it;
  const double frequency_low = *frequency_it;

  const double phi_high = *(phi_it + 1);
  const double theta_high = *(theta_it + 1);
  const double frequency_high = *(frequency_it + 1);

  const double phi_weight_0 = (phi_high - phi) / (phi_high - phi_low);
  const double theta_weight_0 = (theta_high - theta) / (theta_high - theta_low);
  const double frequency_weight_0 =
      (frequency_high - frequency) / (frequency_high - frequency_low);

  const double phi_weight_1 = 1.0 - phi_weight_0;
  const double theta_weight_1 = 1.0 - theta_weight_0;
  const double frequency_weight_1 = 1.0 - frequency_weight_0;

  const std::size_t phi_start = std::distance(phis_.begin(), phi_it);
  const std::size_t theta_start = std::distance(thetas_.begin(), theta_it);
  const std::size_t frequency_start =
      std::distance(frequencies_.begin(), frequency_it);

  return grid_(phi_start, theta_start, frequency_start) *
             (phi_weight_0 * theta_weight_0 * frequency_weight_0) +
         grid_(phi_start, theta_start, frequency_start + 1) *
             (phi_weight_0 * theta_weight_0 * frequency_weight_1) +
         grid_(phi_start, theta_start + 1, frequency_start) *
             (phi_weight_0 * theta_weight_1 * frequency_weight_0) +
         grid_(phi_start, theta_start + 1, frequency_start + 1) *
             (phi_weight_0 * theta_weight_1 * frequency_weight_1) +
         grid_(phi_start + 1, theta_start, frequency_start) *
             (phi_weight_1 * theta_weight_0 * frequency_weight_0) +
         grid_(phi_start + 1, theta_start, frequency_start + 1) *
             (phi_weight_1 * theta_weight_0 * frequency_weight_1) +
         grid_(phi_start + 1, theta_start + 1, frequency_start) *
             (phi_weight_1 * theta_weight_1 * frequency_weight_0) +
         grid_(phi_start + 1, theta_start + 1, frequency_start + 1) *
             (phi_weight_1 * theta_weight_1 * frequency_weight_1);
}

}  // namespace everybeam
