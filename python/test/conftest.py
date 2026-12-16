# Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

import h5py
import numpy as np
import pytest


@pytest.fixture
def eep_grid_filename(tmp_path):
    """Create a temporary file with fixed gridded EEP values for testing."""
    filename = tmp_path / "test_eep_grid.h5"
    with h5py.File(filename, "w") as f:
        group = f.create_group("averageEEP")
        group.create_dataset("Phi", data=[-10, 10.0])
        group.create_dataset("Theta", data=[-10, 10.0])
        group.create_dataset("Freq", data=[1e6, 2e6])
        # All EEP values are 3 in the generated file.
        group.create_dataset("averageEEP", data=3 * np.ones((2, 2, 2, 4, 2)))
    return str(filename)
