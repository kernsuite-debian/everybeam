// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef EVERYBEAM_TYPES_H_
#define EVERYBEAM_TYPES_H_

#include <array>
#include <complex>
#include <cstring>
#include <ostream>

// Common define for public API symbols.
#define EVERYBEAM_PUBLIC_API [[gnu::visibility("default")]]

// There are still some spots where an internal symbol has to be publicly
// visible. Otherwise errors occur, e.g., when linking the python binary
// wheel against the main everybeam library. Mark those spots differently.
#define EVERYBEAM_VISIBLE EVERYBEAM_PUBLIC_API

namespace everybeam {

/** Print the contents of a static array. */
template <typename T, size_t N>
std::ostream& operator<<(std::ostream& out, const std::array<T, N>& obj);

/** Type used for 2-dimensional real vectors. */
typedef std::array<double, 2> vector2r_t;

/** Type used for 3-dimensional real vectors. */
typedef std::array<double, 3> vector3r_t;

typedef std::array<vector3r_t, 16> TileConfig;

template <typename T, size_t N>
std::ostream& operator<<(std::ostream& out, const std::array<T, N>& obj) {
  out << "[";
  for (auto it : obj) {
    out << it;
    if (it != *obj.rbegin()) out << ", ";
  }
  out << "]";
  return out;
}

}  // namespace everybeam

#endif  // EVERYBEAM_TYPES_H
