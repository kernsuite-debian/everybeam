// Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "skalowelementresponse.h"

#include <filesystem>
#include <iostream>
#include <iterator>
#include <mutex>
#include <span>
#include <string>
#include <vector>

#include <omp.h>

#include <ska-sdp-func/utility/sdp_mem.h>
#include <ska-sdp-func/station_beam/sdp_element_spherical_wave_feko.h>

namespace {

struct SdpMemDeleter {
  void operator()(sdp_Mem* mem) const { sdp_mem_free(mem); }
};

using SdpMemPtr = std::unique_ptr<sdp_Mem, SdpMemDeleter>;

void SdpFuncRaiseOnError(sdp_Error status) {
  if (status != SDP_SUCCESS) {
    throw std::runtime_error(
        "Error in call to function in ska-sdp-func. Error code = " +
        std::to_string(status));
  }
}

/// Maps C++ types to sdp_MemType values.
template <typename T>
struct SdpMemTypeTraits;

template <>
struct SdpMemTypeTraits<double> {
  static constexpr sdp_MemType mem_type = sdp_MemType::SDP_MEM_DOUBLE;
};

template <>
struct SdpMemTypeTraits<std::complex<double>> {
  static constexpr sdp_MemType mem_type = sdp_MemType::SDP_MEM_COMPLEX_DOUBLE;
};

template <typename T, std::size_t N>
SdpMemPtr CreateHostMemoryFromPointer(T* data_set,
                                      const std::array<int64_t, N>& shape) {
  sdp_Error status{SDP_SUCCESS};
  sdp_Mem* sdp_mem = sdp_mem_create_wrapper(
      data_set, SdpMemTypeTraits<T>::mem_type, SDP_MEM_CPU, shape.size(),
      shape.data(), nullptr, &status);
  SdpFuncRaiseOnError(status);
  return SdpMemPtr(sdp_mem);
}

template <typename T, std::size_t N>
SdpMemPtr CreateRoHostMemoryFromPointer(const T* data_set,
                                        const std::array<int64_t, N>& shape) {
  SdpMemPtr sdp_mem_ptr =
      CreateHostMemoryFromPointer(const_cast<T*>(data_set), shape);
  sdp_mem_set_read_only(sdp_mem_ptr.get(), true);
  return sdp_mem_ptr;
}

std::string GetStringElement(const std::string& string_to_split, char separator,
                             int index) {
  std::stringstream string_stream(string_to_split);
  std::string element;
  for (int i = 0; i < index; i++) {
    std::getline(string_stream, element, separator);
  }
  return element;
}

/// Returns the frequency in MHz encoded in the FEKO coefficients file name.
float ParseFrequencyFromPath(const std::filesystem::path& path) {
  const int kFrequencyElementPosition = 7;
  const std::string file_name = path.stem();
  const std::string frequency_string =
      GetStringElement(file_name, '_', kFrequencyElementPosition);
  return std::stof(frequency_string);
}

std::vector<std::filesystem::path> ListFekoCoefficientsFilesInPath(
    const std::filesystem::path& path) {
  std::vector<std::filesystem::path> coefficient_paths;
  for (const auto& entry : std::filesystem::directory_iterator(path)) {
    if (std::filesystem::is_regular_file(entry) &&
        entry.path().extension().compare(".h5") == 0) {
      coefficient_paths.emplace_back(entry.path());
    }
  }
  return coefficient_paths;
}

/**
 * Generates square root values up to sqrt(2 * l_max + 1),
 * for use in sdp_element_beam_spherical_wave_feko calls.
 */

sdp_Mem* CreateSquareRoots(size_t l_max) {
  sdp_Error status = SDP_SUCCESS;

  const int64_t root_n_size = 2 * l_max + 1;
  sdp_Mem* root_n = sdp_mem_create(sdp_MemType::SDP_MEM_DOUBLE, SDP_MEM_CPU, 1,
                                   &root_n_size, &status);
  SdpFuncRaiseOnError(status);
  double* root_n_data = static_cast<double*>(sdp_mem_data(root_n));
  for (int64_t i = 0; i < root_n_size; ++i) {
    root_n_data[i] = std::sqrt(static_cast<double>(i));
  }
  return root_n;
}

/** Generates workspace for sdp_element_beam_spherical_wave_feko calls. */
SdpMemPtr CreateWorkspace(size_t l_max, size_t n_points) {
  sdp_Error status = SDP_SUCCESS;

  const int64_t workspace_size = (l_max + 2) * n_points;
  sdp_Mem* workspace = sdp_mem_create(sdp_MemType::SDP_MEM_DOUBLE, SDP_MEM_CPU,
                                      1, &workspace_size, &status);
  SdpFuncRaiseOnError(status);
  return SdpMemPtr(workspace);
}

class OmpSingleThreadedSection {
 public:
  OmpSingleThreadedSection() {
    num_threads_ = omp_get_max_threads();
    max_active_levels_ = omp_get_max_active_levels();

    omp_set_num_threads(1);
    omp_set_max_active_levels(1);
  }
  ~OmpSingleThreadedSection() {
    omp_set_num_threads(num_threads_);
    omp_set_max_active_levels(max_active_levels_);
  }

 private:
  int num_threads_;
  int max_active_levels_;
};

}  // namespace

namespace everybeam {
// Define the static member variables.
std::filesystem::path SkaLowFekoElementResponse::coefficients_path_;
SkaLowFekoElementResponse::CoefficientsMap
    SkaLowFekoElementResponse::coefficients_map_;
std::mutex SkaLowFekoElementResponse::mutex_;

const SkaLowFekoCoefficients&
SkaLowFekoElementResponse::FindClosestCoefficients(double frequency) const {
  CoefficientsMap::const_iterator iterator =
      coefficients_map_.lower_bound(frequency);
  if (iterator == coefficients_map_.begin()) [[unlikely]] {
    // Do not modify iterator.
  } else if (iterator == coefficients_map_.end()) [[unlikely]] {
    --iterator;
  } else [[likely]] {
    const float right_distance = iterator->first - frequency;
    const float left_distance = frequency - std::prev(iterator)->first;
    if (right_distance >= left_distance) --iterator;
  }
  return *iterator->second;
}

void SkaLowFekoElementResponse::UpdateCoefficientsMap(const std::string& path) {
  std::unique_lock<std::mutex> lock(mutex_);
  const float kMHzToHz = 1.0e6;
  if (coefficients_path_.empty()) {
    coefficients_path_ = path;

    for (const std::filesystem::path& file_path :
         ListFekoCoefficientsFilesInPath(path)) {
      // File names encode the frequency in MHz, but EveryBeam works with
      // frequencies in Hz.
      coefficients_map_.emplace(
          ParseFrequencyFromPath(file_path) * kMHzToHz,
          std::make_unique<SkaLowFekoCoefficients>(file_path.string()));
    }
  } else if (!std::filesystem::equivalent(coefficients_path_, path)) {
    throw std::runtime_error(
        "SkaLowFekoElementResponse: Using different coefficient paths "
        "is not supported. Current path: " +
        coefficients_path_.string() + " New path: " + path);
  }  // else the same path is already in use; do nothing.
}

SkaLowFekoElementResponse::SkaLowFekoElementResponse(const std::string& path,
                                                     size_t l_max)
    : l_max_(l_max) {
  UpdateCoefficientsMap(path);

  // If l_max is not specified, take the maximum from all coefficient files.
  if (l_max_ == 0) {
    for (const auto& map_element : coefficients_map_) {
      l_max_ = std::max(l_max_, map_element.second->GetLMax());
    }
  }

  root_n_ = CreateSquareRoots(l_max_);
}

SkaLowFekoElementResponse::~SkaLowFekoElementResponse() {
  sdp_mem_free(root_n_);
}

std::vector<aocommon::MC2x2> SkaLowFekoElementResponse::Response(
    int element_id, double frequency, std::span<const double> thetas,
    std::span<const double> phis_x, std::span<const double> phis_y) const {
  const size_t n_points = thetas.size();
  constexpr size_t kNCorrelations = 4;
  constexpr size_t kNCoefficientsDimensions = 2;
  constexpr size_t kNResponseDimensions = 2;
  constexpr size_t kNInputDimensions = 1;

  if (phis_x.size() < n_points || phis_y.size() < n_points) {
    throw std::runtime_error(
        "SkaLowFekoElementResponse::Response: phi arrays may not be smaller "
        "than theta array.");
  }

  const SkaLowFekoCoefficients& feko_coefficients =
      FindClosestCoefficients(frequency);

  const size_t coefficients_l_max = feko_coefficients.GetLMax();
  const size_t local_l_max = std::min(coefficients_l_max, l_max_);
  xt::xtensor<std::complex<double>, kNCoefficientsDimensions> coefficients =
      feko_coefficients.ReadCoefficients(element_id, local_l_max);

  xt::xtensor<std::complex<double>, kNResponseDimensions> response_data(
      {n_points, kNCorrelations});

  const std::array<int64_t, kNResponseDimensions> response_shape = {
      static_cast<int64_t>(n_points), static_cast<int64_t>(kNCorrelations)};
  const std::array<int64_t, kNInputDimensions> input_values_shape = {
      static_cast<int64_t>(n_points)};
  const std::array<int64_t, kNCoefficientsDimensions> coefficients_shape = {
      static_cast<int64_t>(coefficients.shape(0)),
      static_cast<int64_t>(coefficients.shape(1))};

  {
    // Disable OpenMP parallelism in ska-sdp-func calls, since EveryBeam may
    // already be running in a multi-threaded environment.
    const OmpSingleThreadedSection omp_single_threaded_section;

    SdpMemPtr theta_ptr =
        CreateRoHostMemoryFromPointer(thetas.data(), input_values_shape);
    SdpMemPtr phi_x_ptr =
        CreateRoHostMemoryFromPointer(phis_x.data(), input_values_shape);
    SdpMemPtr phi_y_ptr =
        CreateRoHostMemoryFromPointer(phis_y.data(), input_values_shape);
    SdpMemPtr coefficients_ptr =
        CreateRoHostMemoryFromPointer(coefficients.data(), coefficients_shape);
    SdpMemPtr workspace_ptr = CreateWorkspace(local_l_max, n_points);
    SdpMemPtr response_ptr =
        CreateHostMemoryFromPointer(response_data.data(), response_shape);

    constexpr bool kUseTicraConvention = false;
    // Since only the coefficients for the specific element_id are loaded in
    // `coefficients` we will use the first element.
    constexpr int kElementId = 0;

    sdp_Error status{SDP_SUCCESS};
    sdp_element_beam_spherical_wave_feko(
        static_cast<int64_t>(n_points), theta_ptr.get(), phi_x_ptr.get(),
        phi_y_ptr.get(), local_l_max, root_n_, kUseTicraConvention,
        coefficients_ptr.get(), workspace_ptr.get(), kElementId,
        response_ptr.get(), &status);
    SdpFuncRaiseOnError(status);
  }

  std::vector<aocommon::MC2x2> responses;
  responses.reserve(n_points);
  // Because of how the design of SKA Low antennas a conjugation and
  // a negation is needed for each evaluated dipole response
  for (size_t i = 0; i < n_points; ++i) {
    responses.emplace_back(
        std::conj(response_data(i, 0)), std::conj(response_data(i, 1)),
        -std::conj(response_data(i, 2)), -std::conj(response_data(i, 3)));
  }
  return responses;
}

aocommon::MC2x2 SkaLowFekoElementResponse::Response(int element_id, double freq,
                                                    double theta,
                                                    double phi) const {
  return Response(element_id, freq, std::span<double>(&theta, 1),
                  std::span<const double>(&phi, 1),
                  std::span<const double>(&phi, 1))
      .front();
}
}  // namespace everybeam
