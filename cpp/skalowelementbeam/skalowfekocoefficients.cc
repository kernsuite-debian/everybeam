// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "skalowfekocoefficients.h"

namespace {

/// Computes the number of spherical harmonics coefficients for a given l_max.
constexpr size_t NumCoefficients(size_t l_max) {
  // For a given l the number of modes are m in [-l, l], thus 2l + 1 modes per
  // l. Total number of coefficients = sum_{l=1}^{l_max} (2l + 1) =
  // l_max^2 + 2*l_max = l_max * (l_max + 2)
  return l_max * (l_max + 2);
}
constexpr size_t kCoefficientsDimensions = 3;
constexpr size_t kModeDimensions = 2;

template <std::size_t N>
void ReadDataSpace(const H5::H5File& file, const std::string& dataset_name,
                   H5::DataSet& dataset, H5::DataSpace& dataspace,
                   std::array<hsize_t, N>& dimensions) {
  if (!H5Lexists(file.getId(), dataset_name.c_str(), H5P_DEFAULT)) {
    throw std::runtime_error("SkaLowFekoCoefficients: Dataset " + dataset_name +
                             " not found in FEKO coefficients file.");
  }
  dataset = file.openDataSet(dataset_name);
  dataspace = dataset.getSpace();

  const int n_dimensions = dataspace.getSimpleExtentNdims();
  if (n_dimensions != N) {
    throw std::runtime_error("SkaLowFekoCoefficients: Dataset " + dataset_name +
                             " has invalid number "
                             "of dimensions. Expected " +
                             std::to_string(N) + ", got " +
                             std::to_string(n_dimensions) + ".");
  }

  dataspace.getSimpleExtentDims(dimensions.data(), nullptr);
}

}  // namespace

namespace everybeam {
SkaLowFekoCoefficients::SkaLowFekoCoefficients(const std::string& path)
    : h5_file_(path, H5F_ACC_RDONLY) {
  ReadLMax();
}

void SkaLowFekoCoefficients::ReadLMax() {
  H5::DataSet dataset;
  H5::DataSpace dataspace;
  std::array<hsize_t, kModeDimensions> dimensions;
  ReadDataSpace(h5_file_, "/modes", dataset, dataspace, dimensions);

  // Read l_max from the last element in the second dimension
  const hsize_t start[kModeDimensions] = {2, dimensions[1] - 1};
  const hsize_t count[kModeDimensions] = {1, 1};
  dataspace.selectHyperslab(H5S_SELECT_SET, count, start);

  // Define memory space for the 2D output
  const hsize_t mem_dims[kModeDimensions] = {1, 1};
  const H5::DataSpace memspace(kModeDimensions, mem_dims);

  // Read l_max
  hsize_t l_max;
  dataset.read(&l_max, H5::PredType::NATIVE_HSIZE, memspace, dataspace);
  l_max_ = l_max;
}

xt::xtensor<std::complex<double>, 2> SkaLowFekoCoefficients::ReadCoefficients(
    size_t element_id, size_t l_max) const {
  if (l_max > this->l_max_) {
    throw std::runtime_error(
        "SkaLowFekoCoefficients:: Requested l_max " + std::to_string(l_max) +
        " exceeds maximum available l_max " + std::to_string(this->l_max_));
  }

  std::unique_lock<std::mutex> lock;
  hbool_t is_threadsafe = false;
  H5is_library_threadsafe(&is_threadsafe);
  if (!is_threadsafe) {
    lock = std::unique_lock(mutex_);
  }

  H5::DataSet dataset;
  H5::DataSpace dataspace;
  std::array<hsize_t, kCoefficientsDimensions> dimensions;
  ReadDataSpace(h5_file_, "/coefficients", dataset, dataspace, dimensions);

  if (element_id >= static_cast<size_t>(dimensions[0])) {
    throw std::runtime_error("SkaLowFekoCoefficients: Requested element_id " +
                             std::to_string(element_id) +
                             " exceeds maximum available element_id " +
                             std::to_string(dimensions[0] - 1));
  }

  if (dimensions[1] < NumCoefficients(l_max)) {
    throw std::runtime_error(
        "SkaLowFekoCoefficients: Dataset has insufficient number of "
        "coefficients for the requested l_max " +
        std::to_string(l_max) +
        ". Available: " + std::to_string(dimensions[1]) +
        ", required: " + std::to_string(NumCoefficients(l_max)) + ".");
  }

  dimensions[1] = NumCoefficients(l_max);

  // Select hyperslab for the specific element
  const hsize_t start[3] = {element_id, 0, 0};
  const hsize_t count[3] = {1, dimensions[1], dimensions[2]};
  dataspace.selectHyperslab(H5S_SELECT_SET, count, start);

  // Define memory space for the 2D output
  const hsize_t mem_dims[2] = {dimensions[1], dimensions[2]};
  const H5::DataSpace memspace(2, mem_dims);

  // Define datatype for complex numbers.
  H5::CompType complex_data_type(sizeof(std::complex<double>));
  complex_data_type.insertMember("r", 0, H5::PredType::NATIVE_DOUBLE);
  complex_data_type.insertMember("i", sizeof(double),
                                 H5::PredType::NATIVE_DOUBLE);

  // Read data
  xt::xtensor<std::complex<double>, 2> coefficients(
      {dimensions[1], dimensions[2]});
  dataset.read(coefficients.data(), complex_data_type, memspace, dataspace);
  return coefficients;
}

}  // namespace everybeam
