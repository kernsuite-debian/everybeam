# Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

import os

import numpy as np

from everybeam import MWA, GridSettings, load_telescope

DATADIR = os.environ["DATA_DIR"]

# Values and reference Jones matrices match cpp/test/tmwa.cc.
TIME = 4.87541808e09
FREQUENCY = 133794999.99999999

# ITRF unit vector for the phase centre (ra=2.18166148, dec=-0.74612826)
# at TIME, using antenna 0 as the measures frame (same as MWA::GetArrayPosition).
# Extracted offline with python-casacore; tests do not import casacore.
PHASE_CENTRE_ITRF = np.array(
    [0.015377932902302969, 0.733576256919629, -0.6794331420113672]
)


def mwa_grid_settings():
    gs = GridSettings()
    gs.width = gs.height = 16
    gs.ra = 2.18166148
    gs.dec = -0.74612826
    gs.dl = gs.dm = np.pi / 180.0
    gs.l_shift = gs.m_shift = 0.0
    return gs


def load_mwa():
    return load_telescope(
        os.path.join(DATADIR, "MWA_MOCK.ms"),
        coeff_path=os.path.join(
            DATADIR, "mwa_full_embedded_element_pattern.h5"
        ),
    )


def test_mwa_load():
    telescope = load_mwa()
    assert type(telescope) is MWA
    assert telescope.nr_stations == 128
    assert telescope.is_homogeneous


def test_mwa_gridded_response():
    telescope = load_mwa()
    grid_response = telescope.gridded_response(
        mwa_grid_settings(), TIME, FREQUENCY, 0
    )

    # Reference pixels from tmwa.cc (16x16 image).
    expected = {
        (0, 8): np.array(
            [
                [-0.2311999 + 0.0294384j, -0.3220813 + 0.03972803j],
                [-0.303604 + 0.0423377j, 0.24611373 - 0.03317199j],
            ]
        ),
        (10, 13): np.array(
            [
                [-0.12771748 + 0.02835142j, -0.0854997 + 0.01720171j],
                [-0.07546211 + 0.01246299j, 0.13993847 - 0.02099818j],
            ]
        ),
        (15, 15): np.array(
            [
                [-0.0289045 + 0.01751916j, -0.01501623 + 0.0077554j],
                [-0.01122625 + 0.00331686j, 0.02796424 - 0.00624412j],
            ]
        ),
    }

    for (x, y), ref in expected.items():
        np.testing.assert_allclose(grid_response[y, x], ref, atol=1e-5)


def test_mwa_station_response():
    telescope = load_mwa()
    grid_response = telescope.gridded_response(
        mwa_grid_settings(), TIME, FREQUENCY, 0
    )
    # Center pixel matches PointResponse at the phase centre (see tmwa.cc).
    center = grid_response[8, 8]

    response_0 = telescope.station_response(
        TIME, 0, FREQUENCY, PHASE_CENTRE_ITRF
    )
    response_1 = telescope.station_response(
        TIME, 1, FREQUENCY, PHASE_CENTRE_ITRF
    )

    np.testing.assert_allclose(response_0, center, atol=1e-5)
    # Homogeneous beam: all stations share the same response.
    np.testing.assert_allclose(response_0, response_1, atol=1e-5)
