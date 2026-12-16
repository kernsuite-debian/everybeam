// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

// Helper functions for reading HDF5 files, which extend HDF5 calls with error
// handling.

#include <H5Cpp.h>

namespace everybeam::h5 {

H5::H5File OpenFile(const std::string& filename);

H5::Group OpenGroup(const H5::H5Location& h5file, const std::string& name);

H5::DataSet OpenDataSet(const H5::H5Location& h5file, const std::string& name);

}  // namespace everybeam::h5
