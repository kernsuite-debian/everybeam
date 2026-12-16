// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

// This test only loads EveryBeam headers and thereby checks that the public
// headers don't use external dependencies like Boost.
// CMake only links the test executable to EveryBeam and not to anything else.

#include "../load.h"

int main() { return 0; }
