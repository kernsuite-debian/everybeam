"""Test w-towers (de)gridding functions for subgrid gridder and degridder."""

from ska_sdp_func.grid_data import (
    GridProjection,
    determine_max_w_tower_height,
    determine_w_step,
)


def test_gridder_determine_w_step():

    proj = GridProjection(0, 0, 0.1, 0.1, 0, 0, 0, 0, 0)
    assert abs(determine_w_step(proj, 0.1, 0.1) - 199.74968) < 1e-5
    assert abs(determine_w_step(proj, 0.1, 0.08) - 194.921745) < 1e-5
    assert abs(determine_w_step(proj, 0.08, 0.08) - 249.79983) < 1e-5

    # Theta doesn't actually matter directly
    proj.theta_l = proj.theta_m = 0.2
    assert abs(determine_w_step(proj, 0.1, 0.08, 0.8) - 194.921745) < 1e-5

    # Shear can make things somewhat worse
    proj.shear_u = 0.1
    assert abs(determine_w_step(proj, 0.1, 0.08, 0.8) - 193.9431136) < 1e-5

    # So can shifts
    proj.shift_l = 0.1
    assert abs(determine_w_step(proj, 0.1, 0.08, 0.8) - 32.4907166) < 1e-5
    proj.shift_m = 0.2
    assert abs(determine_w_step(proj, 0.1, 0.08, 0.8) - 9.62816362) < 1e-5

    # ... in fact, this is equivalent to making the field of view large enough
    # to cover shifted image
    proj.shift_l = proj.shift_m = 0
    assert abs(determine_w_step(proj, 0.3, 0.48, 0.8) - 9.62816362) < 1e-5


def test_determine_max_w_tower_height():

    proj = GridProjection(96, 96, 0.1, 0.1, 0, 0, 0, 0, 0)
    pars = {"proj": proj, "fov_l": 0.05, "fov_m": 0.05}
    pars["w_step"] = determine_w_step(**pars)
    pars["support"] = pars["w_support"] = 8
    pars["oversampling"] = pars["w_oversampling"] = 1024

    # Larger subgrids allow larger w-towers
    pars["subgrid_size"] = 64
    for err, hgt in [(1e-2, 12), (1e-3, 8), (None, 6)]:
        height = determine_max_w_tower_height(**pars, target_err=err)
        assert abs(height - hgt) <= 1

    # Larger subgrids allow larger w-towers
    proj.size_l = proj.size_m = 256 - 64
    pars["subgrid_size"] = 128
    for err, hgt in [(1e-2, 30), (1e-3, 24), (None, 22)]:
        height = determine_max_w_tower_height(**pars, target_err=err)
        assert abs(height - hgt) <= 1
