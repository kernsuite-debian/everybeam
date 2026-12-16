// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "h5.h"

#include <filesystem>

namespace everybeam::h5 {

H5::H5File OpenFile(const std::string& filename) {
  if (!std::filesystem::exists(filename)) {
    throw std::invalid_argument("File not found: '" + filename + "'.");
  }

  H5::H5File h5file;
  try {
    h5file.openFile(filename.c_str(), H5F_ACC_RDONLY);
  } catch (const H5::FileIException& exception) {
    throw std::runtime_error("Error opening '" + filename + "'" + ": " +
                             exception.getDetailMsg());
  }

  return h5file;
}

H5::Group OpenGroup(const H5::H5Location& h5file, const std::string& name) {
  if (!h5file.nameExists(name)) {
    throw std::invalid_argument("Group '" + name + "' not found in '" +
                                h5file.getFileName() + "'.");
  }

  try {
    return h5file.openGroup(name);
  } catch (H5::Exception& exception) {
    throw std::runtime_error("Error reading group '" + name + "' from '" +
                             h5file.getFileName() +
                             "': " + exception.getDetailMsg());
  }
}

H5::DataSet OpenDataSet(const H5::H5Location& h5file, const std::string& name) {
  if (!h5file.nameExists(name)) {
    throw std::invalid_argument("Dataset '" + name + "' not found in '" +
                                h5file.getFileName() + "'.");
  }

  try {
    return h5file.openDataSet(name);
  } catch (H5::Exception& exception) {
    throw std::runtime_error("Error reading dataset '" + name + "' from '" +
                             h5file.getFileName() +
                             "': " + exception.getDetailMsg());
  }
}

}  // namespace everybeam::h5
