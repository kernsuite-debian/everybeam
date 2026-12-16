# See the LICENSE file at the top-level directory of this distribution.

"""Test w-towers (de)gridding functions for subgrid gridder and degridder."""

import struct
import time

import numpy
import pytest

try:
    import cupy
except ImportError:
    cupy = None

try:
    import matplotlib.pyplot as plt
except ImportError:
    plt = None

import wtowers_reference as ref_impl

import ska_sdp_func.grid_data as sdp_grid_func

C_0 = 299792458.0


def baselines(ants_uvw):
    res = []
    for i in range(ants_uvw.shape[0]):
        for j in range(i + 1, ants_uvw.shape[0]):
            res.append(ants_uvw[j] - ants_uvw[i])
    return numpy.array(res)


def xyz_to_uvw(xyz, ha, dec):
    x, y, z = numpy.hsplit(xyz, 3)
    u = x * numpy.cos(ha) - y * numpy.sin(ha)
    v0 = x * numpy.sin(ha) + y * numpy.cos(ha)
    w = z * numpy.sin(dec) - v0 * numpy.cos(dec)
    v = z * numpy.cos(dec) + v0 * numpy.sin(dec)
    return numpy.hstack([u, v, w])


def xyz_to_baselines(ants_xyz, ha_range, dec):
    return numpy.concatenate(
        [baselines(xyz_to_uvw(ants_xyz, hax, dec)) for hax in ha_range]
    )


def vlaa_uvw(
    ha_start_deg: float = 0,
    ha_end_deg: float = 90,
    ha_steps: int = 8,
    dec_deg: float = 85,
):
    """
    Generate UVW for a simple VLA-A layout

    :param ha_start_deg: Hour angle at start of observation, in degrees
    :param ha_end_deg: Hour angle at end of observation, in degrees
    :param ha_steps: Visibility dumps taken during observation
    :param dec_deg: Declination of phase centre, in degrees
    :returns: List of UVW coordinates, in meters
    """
    ha_range = numpy.arange(
        numpy.radians(ha_start_deg),
        numpy.radians(ha_end_deg),
        numpy.radians((ha_end_deg - ha_start_deg) / ha_steps),
    )
    dec = numpy.radians(dec_deg)
    vlas = numpy.array(
        [
            (-401.2842, -270.6395, 1.3345),
            (-1317.9926, -889.0279, 2.0336),
            (-2642.9943, -1782.7459, 7.8328),
            (-4329.9414, -2920.6298, 4.217),
            (-6350.012, -4283.1247, -6.0779),
            (-8682.4872, -5856.4585, -7.3861),
            (-11311.4962, -7629.385, -19.3219),
            (-14224.3397, -9594.0268, -32.2199),
            (-17410.1952, -11742.6658, -52.5716),
            (438.6953, -204.4971, -0.1949),
            (1440.9974, -671.8529, 0.6199),
            (2889.4597, -1347.2324, 12.4453),
            (4733.627, -2207.126, 19.9349),
            (6942.0661, -3236.8423, 28.0543),
            (9491.9269, -4425.5098, 19.3104),
            (12366.0731, -5765.3061, 13.8351),
            (15550.4596, -7249.6904, 25.3408),
            (19090.2771, -8748.4418, -53.2768),
            (-38.0377, 434.7135, -0.026),
            (-124.9775, 1428.1567, -1.4012),
            (-259.3684, 2963.3547, -0.0815),
            (-410.6587, 4691.5051, -0.3722),
            (-602.292, 6880.1408, 0.5885),
            (-823.5569, 9407.5172, 0.0647),
            (-1072.9272, 12255.8935, -4.2741),
            (-1349.2489, 15411.7447, -7.7693),
            (-1651.4637, 18863.4683, -9.2248),
        ]
    )
    return xyz_to_baselines(vlas, ha_range, dec)


def test_uvw_bounds():

    uvws = vlaa_uvw(ha_steps=32)
    freq0 = C_0
    dfreq = C_0 / 10
    ch_count = 20
    num_uvw = uvws.shape[0]
    start_chs = numpy.zeros((num_uvw), dtype=numpy.int32)
    end_chs = numpy.ones((num_uvw), dtype=numpy.int32) * (ch_count)

    CHUNKS = 32
    for uvw_cnk, start_cnk, end_cnk in zip(
        numpy.split(uvws, CHUNKS),
        numpy.split(start_chs, CHUNKS),
        numpy.split(end_chs, CHUNKS),
    ):
        uvw_min, uvw_max = ref_impl.uvw_bounds_all(
            uvw_cnk, freq0, dfreq, start_cnk, end_cnk
        )
        uvw_min2, uvw_max2 = sdp_grid_func.uvw_bounds_all(
            uvw_cnk, freq0, dfreq, start_cnk, end_cnk
        )
        numpy.testing.assert_allclose(uvw_min2, uvw_min)
        numpy.testing.assert_allclose(uvw_max2, uvw_max)


def test_gridder_wtower_uvw():
    # Common parameters
    image_size = 256  # Total image size in pixels
    subgrid_size = image_size // 4  # Needs to be even.
    theta = 0.008  # Total image size in directional cosines.
    shear_u = 0.2
    shear_v = 0.1
    support = 10
    oversampling = 16 * 1024
    w_step = 280
    w_support = 10
    w_oversampling = 16 * 1024
    print("Grid size: ", image_size / theta, "wavelengths")
    idu = 8
    idv = 9
    idw = 12

    # Create an image for input to degridding.
    numpy.random.seed(123)
    image = numpy.zeros((subgrid_size, subgrid_size))
    image[subgrid_size // 4, subgrid_size // 4] = 1.0
    image[5 * subgrid_size // 6, 2 * subgrid_size // 6] = 0.5

    ch_count = 2
    freq0_hz = C_0
    dfreq_hz = C_0 / 10
    uvw = vlaa_uvw()
    num_uvw = uvw.shape[0]
    start_chs = numpy.zeros((num_uvw), dtype=numpy.int32)
    end_chs = numpy.ones((num_uvw), dtype=numpy.int32) * (ch_count)

    # Clamp visibility bounds to subgrid, make sure we're actually
    # testing something
    for axis, off in [(0, idu), (1, idv)]:
        start_chs, end_chs = ref_impl.clamp_channels_single(
            uvw[:, axis],
            freq0_hz,
            dfreq_hz,
            start_chs,
            end_chs,
            (off - subgrid_size // 2 + support // 2) / theta,
            (off + subgrid_size // 2 - support // 2) / theta,
        )
    vis_count = numpy.sum(end_chs - start_chs)
    print("Visibilities:", vis_count)
    assert vis_count > 600

    # Create the reference (de)gridder.
    t0 = time.time()
    gridder_ref = ref_impl.WtowerUVWGridKernel(
        image_size,
        subgrid_size,
        theta,
        w_step,
        shear_u,
        shear_v,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )
    t1_r = time.time() - t0
    print(f"Reference uvw (de)gridder creation took {t1_r:.4f} s.")

    # Create the PFL (de)gridder.
    t0 = time.time()
    gridder = sdp_grid_func.GridderWtowerUVW(
        sdp_grid_func.GridProjection(
            image_size, image_size, theta, theta, 0, 0, 0, shear_u, shear_v
        ),
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )
    t1 = time.time() - t0
    print(
        f"PFL uvw (de)gridder creation took {t1:.4f} s. "
        f"(speed-up: {t1_r / t1:.0f})"
    )

    # Call the reference degridder.
    t0 = time.time()
    vis_ref = gridder_ref.degrid_subgrid(
        image,
        (idu, idv, idw),
        ch_count,
        freq0_hz,
        dfreq_hz,
        uvw,
        start_chs,
        end_chs,
    )
    t1_r = time.time() - t0
    print(f"Reference uvw degrid_subgrid took {t1_r:.4f} s.")
    assert numpy.sum(vis_ref != 0) == vis_count

    # Call the degridder in PFL.
    t0 = time.time()
    vis = gridder.degrid_subgrid(
        image,
        (idu, idv, idw),
        ch_count,
        freq0_hz,
        dfreq_hz,
        uvw,
        start_chs,
        end_chs,
    )
    t1 = time.time() - t0
    print(f"PFL uvw degrid took {t1:.4f} s. (speed-up: {t1_r / t1:.0f})")
    assert numpy.sum(vis != 0) == vis_count

    # Check results from both are the same.
    for r in range(num_uvw):
        numpy.testing.assert_allclose(
            vis[r, :],
            vis_ref[r, :],
            atol=5e-13,
            rtol=5e-11,
            err_msg=(
                f"degridded data for row {r} is not consistent: "
                f"uvw={uvw[r, :]}"
            ),
        )

    # Generate reference subgrid.
    img_ref = numpy.zeros((subgrid_size, subgrid_size), dtype=complex)
    t0 = time.time()
    gridder_ref.grid_subgrid(
        vis_ref,
        uvw,
        start_chs,
        end_chs,
        ch_count,
        freq0_hz,
        dfreq_hz,
        img_ref,
        (idu, idv, idw),
    )
    t1_r = time.time() - t0
    print(f"Reference uvw grid_subgrid took {t1_r:.4f} s.")

    # Call the gridder in PFL.
    img_tst = numpy.zeros_like(img_ref)
    t0 = time.time()
    gridder.grid_subgrid(
        vis_ref,
        uvw,
        start_chs,
        end_chs,
        ch_count,
        freq0_hz,
        dfreq_hz,
        img_tst,
        (idu, idv, idw),
    )
    t1 = time.time() - t0
    print(f"PFL uvw grid took {t1:.4f} s. (speed-up: {t1_r / t1:.0f})")

    # Check results from both are the same.
    assert numpy.max(numpy.abs(img_tst - img_ref)) < 1e-10


def test_make_kernel():

    support = 8
    oversampling = 16 * 1024

    # Check make_kernel for consistency.
    window = numpy.random.random_sample((support))
    t0 = time.time()
    kernel_ref = numpy.array(
        ref_impl.make_kernel(window, support, oversampling)
    )
    t1_r = time.time() - t0
    print(f"Reference make_kernel took {t1_r:.4f} s.")
    kernel_pfl = numpy.zeros_like(kernel_ref)
    t0 = time.time()
    sdp_grid_func.make_kernel(window, kernel_pfl)
    t1 = time.time() - t0
    print(f"PFL make_kernel took {t1:.4f} s. (speed-up: {t1_r / t1:.0f})")
    numpy.testing.assert_allclose(
        kernel_ref, kernel_pfl, atol=5e-12, rtol=5e-7
    )


def test_make_kernel_pswf():

    support = 8
    oversampling = 16 * 1024

    # Check make_kernel_pswf for consistency.
    t0 = time.time()
    pswf_kernel_ref = numpy.array(
        ref_impl.make_pswf_kernel(support, support, oversampling)
    )
    t1_r = time.time() - t0
    print(f"Reference make_pswf_kernel took {t1_r:.4f} s.")
    pswf_kernel_pfl = numpy.zeros_like(pswf_kernel_ref)
    t0 = time.time()
    sdp_grid_func.make_pswf_kernel(support, pswf_kernel_pfl)
    t1 = time.time() - t0
    print(f"PFL make_pswf_kernel took {t1:.4f} s. (speed-up: {t1_r / t1:.0f})")
    numpy.testing.assert_allclose(pswf_kernel_ref, pswf_kernel_pfl)


def test_make_w_pattern():

    # Common parameters
    image_size = 256  # Total image size in pixels
    subgrid_size = image_size // 4  # Needs to be even.
    theta = 0.008  # Total image size in directional cosines.
    shear_u = 0.2
    shear_v = 0.1
    w_step = 280

    # Check make_w_pattern for consistency.
    t0 = time.time()
    w_pattern_ref = ref_impl.make_w_pattern(
        subgrid_size, theta, shear_u, shear_v, w_step
    )
    t1_r = time.time() - t0
    print(f"Reference make_w_pattern took {t1_r:.4f} s.")
    w_pattern_pfl = numpy.zeros_like(w_pattern_ref)
    t0 = time.time()
    w_pattern_pfl = sdp_grid_func.make_w_pattern(
        sdp_grid_func.GridProjection(
            subgrid_size, subgrid_size, theta, theta, 0, 0, 0, shear_u, shear_v
        ),
        w_step,
    )
    t1 = time.time() - t0
    print(f"PFL make_w_pattern took {t1:.4f} s. (speed-up: {t1_r / t1:.0f})")
    numpy.testing.assert_allclose(w_pattern_ref, w_pattern_pfl)


def test_gridder_wtower_uvw_gpu():
    # Common parameters
    image_size = 2048  # Total image size in pixels
    subgrid_size = image_size // 4  # Needs to be even.
    theta = 0.002  # Total image size in directional cosines.
    shear_u = 0.2
    shear_v = 0.1
    support = 10
    oversampling = 16 * 1024
    w_step = 280
    w_support = 10
    w_oversampling = 16 * 1024
    print("Grid size: ", image_size / theta, "wavelengths")
    idu = 80
    idv = 90
    idw = 0

    # Create an image for input to degridding.
    float_type = numpy.float64
    complex_type = numpy.complex128
    numpy.random.seed(123)
    image = numpy.zeros((subgrid_size, subgrid_size), dtype=float_type)
    image[subgrid_size // 4, subgrid_size // 4] = 1.0
    image[5 * subgrid_size // 6, 2 * subgrid_size // 6] = 0.5

    ch_count = 2
    freq0_hz = C_0
    dfreq_hz = C_0 / 100
    uvw = vlaa_uvw()
    num_uvw = uvw.shape[0]
    uvw = uvw.astype(float_type)
    start_chs = numpy.zeros((num_uvw), dtype=numpy.int32)
    end_chs = numpy.ones((num_uvw), dtype=numpy.int32) * (ch_count)

    # Create the PFL (de)gridder.
    gridder = sdp_grid_func.GridderWtowerUVW(
        sdp_grid_func.GridProjection(
            image_size, image_size, theta, theta, 0, 0, 0, shear_u, shear_v
        ),
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )

    # Call the degridder with data in CPU memory.
    vis0 = numpy.zeros((num_uvw, ch_count), dtype=complex_type)
    t0 = time.time()
    gridder.degrid_subgrid(
        image,
        (idu, idv, idw),
        ch_count,
        freq0_hz,
        dfreq_hz,
        uvw,
        start_chs,
        end_chs,
        vis0,
    )
    t1_r = time.time() - t0
    print(f"PFL CPU degrid took {t1_r:.4f} s.")

    # Call the gridder with data in CPU memory.
    img0 = numpy.zeros((subgrid_size, subgrid_size), dtype=complex_type)
    t0 = time.time()
    gridder.grid_subgrid(
        vis0,
        uvw,
        start_chs,
        end_chs,
        ch_count,
        freq0_hz,
        dfreq_hz,
        img0,
        (idu, idv, idw),
    )
    t1_r = time.time() - t0
    print(f"PFL CPU grid took {t1_r:.4f} s.")

    if cupy:
        # Copy data to GPU memory.
        image_gpu = cupy.asarray(image)
        uvw_gpu = cupy.asarray(uvw)
        start_chs_gpu = cupy.asarray(start_chs)
        end_chs_gpu = cupy.asarray(end_chs)

        # Call the degridder with data in GPU memory.
        vis_gpu = cupy.zeros((num_uvw, ch_count), dtype=complex_type)
        t0 = time.time()
        gridder.degrid_subgrid(
            image_gpu,
            (idu, idv, idw),
            ch_count,
            freq0_hz,
            dfreq_hz,
            uvw_gpu,
            start_chs_gpu,
            end_chs_gpu,
            vis_gpu,
        )
        t1 = time.time() - t0
        print(f"PFL GPU degrid took {t1:.4f} s.")

        # Check results from both are the same.
        vis = cupy.asnumpy(vis_gpu)
        numpy.testing.assert_allclose(vis, vis0, atol=1e-7)

        # Call the gridder with data in GPU memory.
        img_gpu = cupy.zeros((subgrid_size, subgrid_size), dtype=complex_type)
        t0 = time.time()
        gridder.grid_subgrid(
            vis_gpu,
            uvw_gpu,
            start_chs_gpu,
            end_chs_gpu,
            ch_count,
            freq0_hz,
            dfreq_hz,
            img_gpu,
            (idu, idv, idw),
        )
        t1 = time.time() - t0
        print(f"PFL GPU grid took {t1:.4f} s.")

        # Check results from both are the same.
        img = cupy.asnumpy(img_gpu)
        numpy.testing.assert_allclose(img, img0, atol=1e-7)


def test_gridder_wtower_uvw_degrid_correct():
    # Common parameters
    image_size = 256  # Total image size in pixels
    subgrid_size = image_size // 4
    theta = 0.1  # Total image size in directional cosines.
    shear_u = 0.2
    shear_v = 0.1
    support = 10
    oversampling = 16 * 1024
    w_step = 280
    w_support = 10
    w_oversampling = 16 * 1024

    # Create a test image.
    image = numpy.random.random_sample((subgrid_size, subgrid_size))
    facet_offset_l = 5
    facet_offset_m = -15

    # Generate reference data.
    gridder_ref = ref_impl.WtowerUVWGridKernel(
        image_size,
        subgrid_size,
        theta,
        w_step,
        shear_u,
        shear_v,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )
    img_ref = gridder_ref.degrid_correct(image, facet_offset_l, facet_offset_m)

    # Call the degrid correction function in PFL.
    gridder = sdp_grid_func.GridderWtowerUVW(
        sdp_grid_func.GridProjection(
            image_size, image_size, theta, theta, 0, 0, 0, shear_u, shear_v
        ),
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )
    img_tst = numpy.array(image)
    gridder.degrid_correct(img_tst, facet_offset_l, facet_offset_m)

    # Check they are the same.
    numpy.testing.assert_allclose(img_tst, img_ref)


def test_gridder_degrid_correct_wstack():
    # Common parameters
    image_size = 256  # Total image size in pixels
    subgrid_size = image_size // 4
    theta = 0.1  # Total image size in directional cosines.
    shear_u = 0.2
    shear_v = 0.1
    support = 10
    oversampling = 16 * 1024
    w_step = 280
    w_support = 10
    w_oversampling = 16 * 1024
    w_offset = 50

    # Create a test image.
    image = numpy.random.random_sample((subgrid_size, subgrid_size)) + 0j
    facet_offset_l = 5
    facet_offset_m = -15

    # Generate reference data.
    gridder_ref = ref_impl.WtowerUVWGridKernelWStack(
        image_size,
        subgrid_size,
        theta,
        w_step,
        shear_u,
        shear_v,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )
    img_ref = gridder_ref.degrid_correct(
        image, facet_offset_l, facet_offset_m, w_offset
    )

    # Call the degrid correction function in PFL.
    gridder = sdp_grid_func.GridderWtowerUVW(
        sdp_grid_func.GridProjection(
            image_size, image_size, theta, theta, 0, 0, 0, shear_u, shear_v
        ),
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )
    img_tst = numpy.array(image)
    gridder.degrid_correct(img_tst, facet_offset_l, facet_offset_m, w_offset)

    # Check they are the same.
    numpy.testing.assert_allclose(img_tst, img_ref)


def test_subgrid_cut_out():
    image_size = 512
    subgrid_size = image_size // 4
    offset_u = -255
    offset_v = -170
    numpy.random.seed(123)
    grid = numpy.random.random_sample((image_size, image_size)) + 0j
    subgrid = numpy.zeros((subgrid_size, subgrid_size), dtype=numpy.complex128)
    subgrid_ref = ref_impl.subgrid_cut_out(
        ref_impl.shift_grid(grid, offset_u, offset_v), subgrid_size
    )
    sdp_grid_func.subgrid_cut_out(grid, offset_u, offset_v, subgrid)

    # Check they are the same.
    numpy.testing.assert_allclose(subgrid, subgrid_ref)

    # Test GPU version.
    if cupy:
        grid_gpu = cupy.asarray(grid)
        subgrid_gpu = cupy.zeros(subgrid.shape, dtype=cupy.complex128)
        sdp_grid_func.subgrid_cut_out(
            grid_gpu, offset_u, offset_v, subgrid_gpu
        )
        subgrid_gpu_copy = cupy.asnumpy(subgrid_gpu)

        # Check they are the same.
        numpy.testing.assert_allclose(subgrid_gpu_copy, subgrid_ref)


def test_subgrid_add():
    image_size = 512
    subgrid_size = image_size // 4
    offset_u = 255
    offset_v = 170
    numpy.random.seed(123)
    subgrid = numpy.random.random_sample((subgrid_size, subgrid_size)) + 0j

    grid_ref = numpy.zeros((image_size, image_size), dtype=numpy.complex128)
    grid_ref += ref_impl.shift_grid(
        ref_impl.grid_pad(subgrid, image_size), -offset_u, -offset_v
    )

    grid = numpy.zeros((image_size, image_size), dtype=numpy.complex128)
    factor = (image_size / subgrid.shape[0]) ** 2
    sdp_grid_func.subgrid_add(grid, -offset_u, -offset_v, subgrid, factor)

    # Check they are the same.
    numpy.testing.assert_allclose(grid, grid_ref)

    # Test GPU version.
    if cupy:
        grid_gpu = cupy.zeros(grid.shape, dtype=cupy.complex128)
        subgrid_gpu = cupy.asarray(subgrid)
        sdp_grid_func.subgrid_add(
            grid_gpu, -offset_u, -offset_v, subgrid_gpu, factor
        )
        grid_gpu_copy = cupy.asnumpy(grid_gpu)

        # Check they are the same.
        numpy.testing.assert_allclose(grid_gpu_copy, grid_ref)


def test_gridder_wstack():
    # Common parameters
    image_size = 512  # Total image size in pixels
    subgrid_size = image_size // 4
    theta = 0.01  # Padded image size in directional cosines.
    fov = theta * 0.8
    shear_u = 0.0
    shear_v = 0.0
    support = 10
    oversampling = 16 * 1024
    w_step = 100
    w_support = 10
    w_oversampling = 16 * 1024

    # Create an image for input to degridding.
    numpy.random.seed(123)
    image = numpy.zeros((image_size, image_size), dtype=numpy.complex128)
    sources = [
        (2, image_size // 4, 2),
        (1, -image_size // 4 + 2, image_size // 4 - 12),
    ]
    for flux, il, im in sources:
        image[il + image_size // 2, im + image_size // 2] += flux

    # Define a visibility set to degrid.
    num_chan = 2
    freq0_hz = C_0
    dfreq_hz = C_0 / 100
    uvw = vlaa_uvw()
    num_rows = uvw.shape[0]
    # plt.scatter(uvw[:,0], uvw[:,1])
    # plt.show()
    start_chs = numpy.zeros((num_rows), dtype=numpy.int32)
    end_chs = numpy.ones((num_rows), dtype=numpy.int32) * num_chan
    flmn = ref_impl.image_to_flmn(image, theta, shear_u, shear_v)
    vis_dft = ref_impl.dft(
        flmn,
        ref_impl.flatten_uvws_wl(
            num_chan, freq0_hz, dfreq_hz, uvw, start_chs, end_chs
        ),
    ).reshape(len(uvw), num_chan)

    # Create the reference kernel.
    t0 = time.time()
    gridder_ref = ref_impl.WtowerUVWGridKernelWStack(
        image_size,
        subgrid_size,
        theta,
        w_step,
        shear_u,
        shear_v,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )
    t1 = time.time() - t0
    print(f"Creating reference gridder kernel took {t1:.4f} s.")
    subgrid_frac = 2 / 3
    t0 = time.time()
    w_tower_height = ref_impl.find_max_w_tower_height(
        gridder_ref, fov, subgrid_frac
    )
    t1 = time.time() - t0
    print(f"w_tower_height is {w_tower_height} (took {t1:.4f} s.)")

    # Call the reference degridding function.
    t0 = time.time()
    vis_ref = ref_impl.degrid_all(
        image,
        num_chan,
        freq0_hz,
        dfreq_hz,
        uvw,
        gridder_ref,
        subgrid_frac,
        w_tower_height,
        True,
    )
    t1 = time.time() - t0
    print(f"REF degrid_all took {t1:.4f} s.")

    # Call the PFL degridding function.
    vis = numpy.zeros_like(vis_dft)
    t0 = time.time()
    proj = sdp_grid_func.GridProjection(
        image_size, image_size, theta, theta, 0, 0, 0, shear_u, shear_v
    )
    sdp_grid_func.wstack_wtower_degrid_all(
        image,
        proj,
        freq0_hz,
        dfreq_hz,
        uvw,
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
        subgrid_frac,
        w_tower_height,
        1,
        vis,
    )
    t1 = time.time() - t0
    print(f"PFL wstack_wtower_degrid_all took {t1:.4f} s.")

    # Check they are the same.
    numpy.testing.assert_allclose(vis, vis_ref)

    # Call the reference gridding function.
    t0 = time.time()
    image_ref = ref_impl.grid_all(
        vis_dft,
        num_chan,
        freq0_hz,
        dfreq_hz,
        uvw,
        gridder_ref,
        subgrid_frac,
        w_tower_height,
        True,
    )
    t1 = time.time() - t0
    print(f"REF grid_all took {t1:.4f} s.")

    # Call the PFL gridding function.
    image_out = numpy.zeros((image_size, image_size), dtype=numpy.complex128)
    t0 = time.time()
    sdp_grid_func.wstack_wtower_grid_all(
        vis_dft,
        freq0_hz,
        dfreq_hz,
        uvw,
        proj,
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
        subgrid_frac,
        w_tower_height,
        1,
        image_out,
    )
    t1 = time.time() - t0
    print(f"PFL wstack_wtower_grid_all took {t1:.4f} s.")

    # Check they are the same, but ignore the pixels around the border.
    left = 30
    right = -30
    im_ref = numpy.real(image_ref[left:right, left:right])
    im_pfl = numpy.real(image_out[left:right, left:right])
    numpy.testing.assert_allclose(im_pfl, im_ref, atol=1e-5)

    if plt:
        im_ratio = im_pfl / im_ref
        im_diff = im_pfl - im_ref
        fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(
            2, 2, figsize=(12, 9), dpi=300
        )
        im = ax1.imshow(im_ref)
        ax1.set_title("Reference w-towers Python gridder")
        fig.colorbar(im, ax=ax1)
        im = ax2.imshow(im_pfl)
        ax2.set_title("PFL w-towers gridder (CPU version)")
        fig.colorbar(im, ax=ax2)
        im = ax3.imshow(im_ratio)
        ax3.set_title("Ratio (PFL / ref)")
        fig.colorbar(im, ax=ax3)
        im = ax4.imshow(im_diff)
        ax4.set_title("Diff (PFL - ref)")
        fig.colorbar(im, ax=ax4)
        plt.savefig("test_verify_gridder_cpu.png")


def test_gpu_gridder_wstack():
    if not cupy:
        return

    # Common parameters
    image_size = 512  # Total image size in pixels
    subgrid_size = image_size // 4
    theta = 0.01  # Padded image size in directional cosines.
    fov = theta * 0.8
    shear_u = 0.0
    shear_v = 0.0
    support = 10
    oversampling = 16 * 1024
    w_step = 100
    w_support = 10
    w_oversampling = 16 * 1024

    # Create an image for input to degridding.
    numpy.random.seed(123)
    image = numpy.zeros((image_size, image_size))
    sources = [
        (2, image_size // 4, 2),
        (1, -image_size // 4 + 2, image_size // 4 - 12),
    ]
    for flux, il, im in sources:
        image[il + image_size // 2, im + image_size // 2] += flux

    # Define a visibility set to degrid.
    num_chan = 8
    freq0_hz = C_0
    dfreq_hz = C_0 / 100
    uvw = vlaa_uvw()
    num_rows = uvw.shape[0]
    # plt.scatter(uvw[:,0], uvw[:,1])
    # plt.show()
    start_chs = numpy.zeros((num_rows), dtype=numpy.int32)
    end_chs = numpy.ones((num_rows), dtype=numpy.int32) * num_chan
    flmn = ref_impl.image_to_flmn(image, theta, shear_u, shear_v)
    vis_dft = ref_impl.dft(
        flmn,
        ref_impl.flatten_uvws_wl(
            num_chan, freq0_hz, dfreq_hz, uvw, start_chs, end_chs
        ),
    ).reshape(len(uvw), num_chan)

    # Create a kernel to pass to find_max_w_tower_height().
    t0 = time.time()
    proj = sdp_grid_func.GridProjection(
        2 * subgrid_size,
        2 * subgrid_size,
        theta,
        theta,
        0,
        0,
        0,
        shear_u,
        shear_v,
    )
    kernel = sdp_grid_func.GridderWtowerUVW(
        proj,
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
    )
    proj.size_l = image_size
    proj.size_m = image_size
    t1 = time.time() - t0
    print(f"Creating gridder kernel took {t1:.4f} s.")
    subgrid_frac = 2 / 3
    t0 = time.time()
    w_tower_height = sdp_grid_func.find_max_w_tower_height(
        kernel, fov, fov, subgrid_frac
    )
    t1 = time.time() - t0
    print(f"w_tower_height is {w_tower_height} (took {t1:.4f} s.)")

    # Call the CPU PFL degridding function.
    vis_ref = numpy.zeros_like(vis_dft)
    t0 = time.time()
    print(proj)
    sdp_grid_func.wstack_wtower_degrid_all(
        image,
        proj,
        freq0_hz,
        dfreq_hz,
        uvw,
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
        subgrid_frac,
        w_tower_height,
        1,
        vis_ref,
    )
    t1 = time.time() - t0
    print(f"PFL wstack_wtower_degrid_all (CPU) took {t1:.4f} s.")

    # Call the CPU PFL gridding function.
    img_ref = numpy.zeros((image_size, image_size))
    t0 = time.time()
    sdp_grid_func.wstack_wtower_grid_all(
        vis_dft,
        freq0_hz,
        dfreq_hz,
        uvw,
        proj,
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
        subgrid_frac,
        w_tower_height,
        1,
        img_ref,
    )
    t1 = time.time() - t0
    print(f"PFL wstack_wtower_grid_all (CPU) took {t1:.4f} s.")
    left = 30
    right = -30
    im_pfl_ref = numpy.real(img_ref[left:right, left:right])

    # Copy data to GPU memory.
    vis_gpu = cupy.zeros(vis_dft.shape, dtype=numpy.complex128)
    image_gpu = cupy.asarray(image)
    uvw_gpu = cupy.asarray(uvw)

    # Call the GPU PFL degridding function.
    t0 = time.time()
    sdp_grid_func.wstack_wtower_degrid_all(
        image_gpu,
        proj,
        freq0_hz,
        dfreq_hz,
        uvw_gpu,
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
        subgrid_frac,
        w_tower_height,
        1,
        vis_gpu,
    )
    t1 = time.time() - t0
    print(f"PFL wstack_wtower_degrid_all (GPU) took {t1:.4f} s.")

    # Check they are the same.
    vis_gpu_copy = cupy.asnumpy(vis_gpu)
    numpy.testing.assert_allclose(vis_gpu_copy, vis_ref, atol=1e-7)

    # Call the GPU PFL gridding function.
    vis_dft_gpu = cupy.asarray(vis_dft)
    img_gpu = cupy.zeros_like(image_gpu)
    t0 = time.time()
    sdp_grid_func.wstack_wtower_grid_all(
        vis_dft_gpu,
        freq0_hz,
        dfreq_hz,
        uvw_gpu,
        proj,
        subgrid_size,
        w_step,
        support,
        oversampling,
        w_support,
        w_oversampling,
        subgrid_frac,
        w_tower_height,
        1,
        img_gpu,
    )
    t1 = time.time() - t0
    print(f"PFL wstack_wtower_grid_all (GPU) took {t1:.4f} s.")

    # Check they are the same, but ignore the pixels around the border.
    img_gpu_copy = cupy.asnumpy(img_gpu)
    left = 30
    right = -30
    im_pfl_gpu = img_gpu_copy[left:right, left:right]
    numpy.testing.assert_allclose(im_pfl_gpu, im_pfl_ref, atol=1e-6)

    if plt:
        im_ratio = im_pfl_gpu / im_pfl_ref
        im_diff = im_pfl_gpu - im_pfl_ref
        fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(
            2, 2, figsize=(12, 9), dpi=300
        )
        im = ax1.imshow(im_pfl_ref)
        ax1.set_title("PFL w-towers gridder (CPU version)")
        fig.colorbar(im, ax=ax1)
        im = ax2.imshow(im_pfl_gpu)
        ax2.set_title("PFL w-towers gridder (GPU version)")
        fig.colorbar(im, ax=ax2)
        im = ax3.imshow(im_ratio)
        ax3.set_title("Ratio (PFL(GPU) / PFL(CPU))")
        fig.colorbar(im, ax=ax3)
        im = ax4.imshow(im_diff)
        ax4.set_title("Diff (PFL(GPU) - PFL(CPU))")
        fig.colorbar(im, ax=ax4)
        plt.savefig("test_verify_gridder_gpu.png")


@pytest.mark.parametrize(
    "variant", ["cpu"] + ["gpu"] if cupy is not None else []
)
@pytest.mark.parametrize("dtype", [numpy.float64, numpy.float32])
def test_gridder_w_corner_cases(variant, dtype):

    # Set up infrastructure to convert arrays to memory space / dtype
    dtype_cpx = (numpy.zeros(1, dtype=dtype) * 1j).dtype

    def to_device(arr):
        if numpy.issubdtype(arr.dtype, numpy.complexfloating):
            arr = arr.astype(dtype_cpx)
        elif numpy.issubdtype(arr.dtype, numpy.floating):
            arr = arr.astype(dtype)
        if variant == "gpu":
            return cupy.asarray(arr)
        else:
            return arr

    # Imaging parameters
    image_size = 256
    theta = 0.1
    oversample = 16 * 1024
    subgrid_size = 128
    w_step = 100
    grid_kernel = sdp_grid_func.GridderWtowerUVW(
        sdp_grid_func.GridProjection(
            image_size, image_size, theta, theta, 0, 0, 0, 0, 0
        ),
        subgrid_size=subgrid_size,
        w_step=w_step,
        support=8,
        oversampling=oversample,
        w_support=8,
        w_oversampling=oversample,
    )

    # Make image, apply correction, extract subgrid
    image = ref_impl.worst_case_image(image_size, theta, 0.075)
    sources_lmn = ref_impl.image_to_flmn(image, theta, 0, 0)
    image = grid_kernel.degrid_correct(image, 0, 0)
    subgrid_image = to_device(
        ref_impl.ifft(
            ref_impl.subgrid_cut_out(ref_impl.fft(image), subgrid_size)
        )
    )

    u = -subgrid_size / theta / 3
    start_chs = to_device(numpy.zeros(1, dtype=numpy.int32))
    end_chs = to_device(numpy.ones(1, dtype=numpy.int32))

    # Infrastructure to find floating point neighbours
    if dtype == numpy.float64:
        int_fmt = ">Q"
        float_fmt = ">d"
    elif dtype == numpy.float32:
        int_fmt = ">i"
        float_fmt = ">f"

    def float_to_int(x):
        return struct.unpack(int_fmt, struct.pack(float_fmt, x))[0]

    def int_to_float(x):
        return struct.unpack(float_fmt, struct.pack(int_fmt, x))[0]

    def float_neighbours(x, count):
        prevs = []
        nexts = []
        p = x
        n = x
        for _ in range((count - 1) // 2):
            p = int_to_float(float_to_int(x) - 1)
            prevs.append(p)
            n = int_to_float(float_to_int(n) + 1)
            nexts.append(n)
        return list(reversed(prevs)) + [x] + nexts

    # Test visibilities that are right at the edge between where their
    # coordinates would be rounded to one or the other w-plane. This
    # triggers a number of tricky corner cases in the calculation of what
    # w-planes are required, the mapping of visibilities to w-planes, as well
    # as in the oversampling calculation along the w-axis.
    for w_plane_ix in range(-2, 3):
        ref_img = None
        for w in float_neighbours(
            w_step * w_plane_ix - w_step / oversample / 2, 3
        ):
            uvws = numpy.array([(u, u, w)], dtype=dtype)

            # Degrid, compare against DFT
            result = grid_kernel.degrid_subgrid(
                subgrid_image,
                (0, 0, 0),
                1,
                C_0,
                0,
                to_device(uvws),
                start_chs,
                end_chs,
            )
            ref = ref_impl.dft(sources_lmn, uvws)
            assert numpy.max(numpy.abs(result[:, 0] - to_device(ref))) < 7.5e-5

            # Grid, compare nearby images (we are looking for "jumps" in the
            # result)
            subgrid_image_out = to_device(numpy.zeros_like(subgrid_image))
            grid_kernel.grid_subgrid(
                result,
                to_device(uvws),
                start_chs,
                end_chs,
                1,
                C_0,
                0,
                subgrid_image_out,
                (0, 0, 0),
            )
            if ref_img is None:
                ref_img = subgrid_image_out
            else:
                assert numpy.max(numpy.abs(ref_img - subgrid_image_out)) < 5e-5
