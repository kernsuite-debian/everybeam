# Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

import numpy as np
import pytest

from everybeam import ElementResponse, ElementResponseModel, Options


@pytest.mark.parametrize("use_string_names", [False, True])
def test_element_response_create(use_string_names):
    """Test creating different ElementResponse types."""
    if use_string_names:
        hamaker_hba = ElementResponse.create("hamaker", "HBA")
        hamaker_lba = ElementResponse.create("hamaker", "LBA")
        lobes = ElementResponse.create("lobes", "CS002LBA")
        lobes_not_found = ElementResponse.create("lobes", "NOT_FOUND_LBA")
        oskar_dipole = ElementResponse.create("oskardipole")
        oskar_wave = ElementResponse.create("oskarsphericalwave")
        skalow_feko = ElementResponse.create("skalow_feko")
    else:
        hamaker_hba = ElementResponse.create(
            ElementResponseModel.hamaker, "HBA"
        )
        hamaker_lba = ElementResponse.create(
            ElementResponseModel.hamaker_lba, "LBA"
        )
        lobes = ElementResponse.create(ElementResponseModel.lobes, "CS002LBA")
        lobes_not_found = ElementResponse.create(
            ElementResponseModel.lobes, "NOT_FOUND_LBA"
        )
        oskar_dipole = ElementResponse.create(
            ElementResponseModel.oskar_dipole
        )
        oskar_wave = ElementResponse.create(
            ElementResponseModel.skala40_spherical
        )
        skalow_feko = ElementResponse.create(ElementResponseModel.skalow_feko)

    assert hamaker_hba.model == ElementResponseModel.hamaker
    assert hamaker_lba.model == ElementResponseModel.hamaker
    assert lobes.model == ElementResponseModel.lobes
    assert lobes_not_found.model == ElementResponseModel.hamaker
    assert oskar_dipole.model == ElementResponseModel.oskar_dipole
    assert oskar_wave.model == ElementResponseModel.skala40_spherical
    assert skalow_feko.model == ElementResponseModel.skalow_feko


def test_skalow_feko_response_with_element_id():
    """Response for a specific element must be nonzero for element_id > 0."""
    element_response = ElementResponse.create(ElementResponseModel.skalow_feko)

    # Compare the single-call and array-call overloads for element_id=1.
    response = element_response.response(1, 100e6, 0.8, 0.3)
    assert response.shape == (2, 2)
    assert np.any(np.abs(response) > 0)

    response_array = element_response.response([1], [100e6], [0.8], [0.3])
    assert response_array.shape == (1, 2, 2)
    assert np.array_equal(response_array[0], response)


def test_eep_grid_create(eep_grid_filename):
    """Test creating an EepGridElementResponse object."""
    eep_options = Options()
    eep_options.element_response_model = ElementResponseModel.gridded_eep
    eep_options.coeff_path = eep_grid_filename
    eep = ElementResponse.create(eep_options)
    assert eep.model == ElementResponseModel.gridded_eep


def test_eep_grid_create_invalid_file():
    """Test creating an EEP ElementResponse object with an invalid file."""
    eep_options = Options()
    eep_options.element_response_model = ElementResponseModel.gridded_eep
    eep_options.coeff_path = "does_not_exist.h5"
    with pytest.raises(ValueError):  # C++ throws std::invalid_argument.
        ElementResponse.create(eep_options)


def test_response():
    """
    Test that response() supports both single values and arrays, and that the
    returned values are equal. Also test that the values with and without an
    element_id argument are equal.
    """
    element_response = ElementResponse.create("hamaker", "LBA")
    response_10 = element_response.response(10e6, 0.0, 0.0)
    response_11 = element_response.response(11e6, 0.1, 0.1)
    response_12 = element_response.response(12e6, 0.2, 0.1)
    response_10_array = element_response.response([10e6], [0.0], [0.0])
    response_all = element_response.response(
        [10e6, 11e6, 12e6], [0.0, 0.1, 0.2], [0.0, 0.1, 0.1]
    )

    response_10_id = element_response.response(0, 10e6, 0.0, 0.0)
    response_11_id = element_response.response(0, 11e6, 0.1, 0.1)
    response_12_id = element_response.response(0, 12e6, 0.2, 0.1)
    response_10_array_id = element_response.response([0], [10e6], [0.0], [0.0])
    response_all_id = element_response.response(
        [0, 0, 0], [10e6, 11e6, 12e6], [0.0, 0.1, 0.2], [0.0, 0.1, 0.1]
    )

    assert response_10.shape == (2, 2)
    assert response_11.shape == (2, 2)
    assert response_12.shape == (2, 2)
    assert response_10_array.shape == (1, 2, 2)
    assert response_all.shape == (3, 2, 2)

    assert np.array_equal(response_10_array[0], response_10)
    assert np.array_equal(response_all[0], response_10)
    assert np.array_equal(response_all[1], response_11)
    assert np.array_equal(response_all[2], response_12)

    assert np.array_equal(response_10, response_10_id)
    assert np.array_equal(response_11, response_11_id)
    assert np.array_equal(response_12, response_12_id)
    assert np.array_equal(response_10_array, response_10_array_id)
    assert np.array_equal(response_all, response_all_id)
