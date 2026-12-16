# See the LICENSE file at the top-level directory of this distribution.
"""Module for (de)gridding utility functions used by w-towers gridders."""

import ctypes
from typing import Optional

import numpy

from ..utility import Lib, Mem


class GridProjection(ctypes.Structure):
    """
    Wrapper for GridProjection structure

    Represents the transformation of pixel coordinates into
    the original ``(l,m,n)`` coordinate system as aligned with the
    ``(u,v,w)`` axes associated with the incoming visibilities.
    We assume that the following transformation has been applied to the
    original ``(l,m,n)`` coordinates::

        (l')   (1  0  shear_u) (l)   (shift_l)
        (m') = (0  1  shear_v) (m) - (shift_m)
        (n')   (0  0  1      ) (n)   (shift_n)

    Corresponding to a phase rotation of the visibilities for the
    visibilities (to implement the shift of the centre), and
    an UVW transformation of::

        (u')    (1         0         0) (u)
        (v') =  (0         1         0) (v)
        (w')    (-shear_u  -shear_v  1) (w)

    to implement the shear. Then image pixel coordinates follow as::

        px_l = size_l (l' / theta_l + 0.5)
        px_m = size_m (m' / theta_m + 0.5)

    We are clearly typically interested in the opposite transformation,
    which is not quite obvious (see px_to_l, px_to_m and lm_to_n)

    :param size_l: Pixel size of image / grid in pixels on l axis
    :param size_m: Pixel size of image / grid in pixels on m axis
    :param theta_l: Size of image in direction cosines / resolution of grid on
        l axis
    :param theta_m: Size of image in direction cosines / resolution of grid on
        m axis
    :param shift_l: Shift to apply to phase (and therefore image) centre
        on l axis
    :param shift_m: Shift to apply to phase (and therefore image) centre
        on m axis
    :param shear_u: Shear to apply to visibilities depending on u coordinate
        (warping the image)
    :param shear_v: Shear to apply to visibilities depending on v coordinate
        (warping the image)
    """

    _fields_ = [
        ("size_l", ctypes.c_int64),
        ("size_m", ctypes.c_int64),
        ("theta_l", ctypes.c_double),
        ("theta_m", ctypes.c_double),
        ("shift_l", ctypes.c_double),
        ("shift_m", ctypes.c_double),
        ("shift_n", ctypes.c_double),
        ("shear_u", ctypes.c_double),
        ("shear_v", ctypes.c_double),
    ]

    def __repr__(self):
        vals = [f"{f}={getattr(self, f)}" for f, _ in self._fields_]
        return f"GridProjection({', '.join(vals)})"


def clamp_channels_single(
    uvws: numpy.ndarray,
    dim: int,
    freq0_hz: float,
    dfreq_hz: float,
    start_ch_in: numpy.ndarray,
    end_ch_in: numpy.ndarray,
    min_u: float,
    max_u: float,
    start_ch_out: numpy.ndarray,
    end_ch_out: numpy.ndarray,
    start_row: int = -1,
    end_row: int = -1,
):
    """
    Clamp channels for a single dimension of an array of uvw coordinates.

    Restricts a channel range such that all visibilities lie in
    the given range in u or v or w.

    :param uvws:
        ``float[uvw_count, 3]`` UVW coordinates of visibilities (in m).
    :param dim: Dimension index (0, 1 or 2) of uvws to check.
    :param freq0_hz: Frequency of first channel, in Hz.
    :param dfreq_hz: Channel width, in Hz.
    :param start_ch_in: Input channel range to clamp (excluding end).
    :param end_ch_in: Input channel range to clamp (excluding end).
    :param min_u: Minimum value for u or v or w (inclusive).
    :param max_u: Maximum value for u or v or w (exclusive).
    :param start_ch_out: Clamped start channel.
    :param end_ch_out: Clamped end channel (excluding end).
    :param start_row: Row (uvw index) at which to start processing data.
    :param end_row: Row (uvw index) at which to stop processing data
        (exclusive).
    """
    Lib.sdp_gridder_clamp_channels_single(
        Mem(uvws),
        dim,
        freq0_hz,
        dfreq_hz,
        Mem(start_ch_in),
        Mem(end_ch_in),
        min_u,
        max_u,
        Mem(start_ch_out),
        Mem(end_ch_out),
        start_row,
        end_row,
    )


def clamp_channels_uv(
    uvws: numpy.ndarray,
    freq0_hz: float,
    dfreq_hz: float,
    start_ch_in: numpy.ndarray,
    end_ch_in: numpy.ndarray,
    min_u: float,
    max_u: float,
    min_v: float,
    max_v: float,
    start_ch_out: numpy.ndarray,
    end_ch_out: numpy.ndarray,
    start_row: int = -1,
    end_row: int = -1,
):
    """
    Clamp channels for (u,v) in an array of uvw coordinates.

    Restricts a channel range such that all visibilities lie in
    the given range in u and v.

    :param uvws:
        ``float[uvw_count, 3]`` UVW coordinates of visibilities (in m).
    :param freq0_hz: Frequency of first channel, in Hz.
    :param dfreq_hz: Channel width, in Hz.
    :param start_ch_in: Input channel range to clamp (excluding end).
    :param end_ch_in: Input channel range to clamp (excluding end).
    :param min_u: Minimum value for u (inclusive).
    :param max_u: Maximum value for u (exclusive).
    :param min_v: Minimum value for v (inclusive).
    :param max_v: Maximum value for v (exclusive).
    :param start_ch_out: Clamped start channel.
    :param end_ch_out: Clamped end channel (excluding end).
    :param start_row: Row (uvw index) at which to start processing data.
    :param end_row: Row (uvw index) at which to stop processing data
        (exclusive).
    """
    Lib.sdp_gridder_clamp_channels_uv(
        Mem(uvws),
        freq0_hz,
        dfreq_hz,
        Mem(start_ch_in),
        Mem(end_ch_in),
        min_u,
        max_u,
        min_v,
        max_v,
        Mem(start_ch_out),
        Mem(end_ch_out),
        start_row,
        end_row,
    )


def determine_max_w_tower_height(
    proj: GridProjection,
    subgrid_size: int,
    fov_l: float,
    fov_m: float,
    w_step: float,
    support: int,
    oversampling: int,
    w_support: int,
    w_oversampling: int,
    subgrid_frac: float = 2.0 / 3.0,
    num_samples: int = 3,
    target_err: Optional[float] = None,
    w_max: float = 0.0,
) -> float:
    """
    Find maximum w-tower height of a given configuration by trial-and-error.

    This is the same as :func:`find_max_w_tower_height()`,
    but without needing to create and supply a gridder kernel.

    :param proj: Image grid projection. If image_size is 0, it will be set to
       twice the subgrid size.
    :param subgrid_size: Sub-grid size in pixels.
    :param theta_l: Total image size on l axis in direction cosines.
    :param theta_m: Total image size on m axis in direction cosines.
    :param fov: Un-padded image field of view on l axis, in direction cosines.
    :param fov: Un-padded image field of view on m axis, in direction cosines.
    :param w_step: Spacing between w-planes.
    :param support: Kernel support size in (u, v).
    :param oversampling: Oversampling factor for uv-kernel.
    :param w_support: Support size in w.
    :param w_oversampling: Oversampling factor for w-kernel.
    :param image_size: Size of test image, in pixels.
        If not specified, defaults to twice the subgrid size.
    :param shear_u: Shear parameter in u (use zero for no shear).
    :param shear_v: Shear parameter in v (use zero for no shear).
    :param subgrid_frac: Fraction of sub-grid to use.
    :param num_samples: Number of sample points to test in u and v directions.
    :param target_err: Target error to use.
        If None, it is determined automatically.
    :param w_max: Maximum w to consider. Providing this sort of hint
        can speed finding the right height up considerably.

    :return: The maximum w-tower height in units of `w_step`.
    """
    if not proj.size_l:
        proj = GridProjection(proj)
        # pylint: disable= attribute-defined-outside-init
        proj.size_l = 2 * subgrid_size
    if not proj.size_m:
        proj = GridProjection(proj)
        # pylint: disable= attribute-defined-outside-init
        proj.size_m = 2 * subgrid_size
    if not target_err:
        target_err = 0.0
    return Lib.sdp_gridder_determine_max_w_tower_height(
        proj,
        subgrid_size,
        w_step,
        w_max,
        support,
        oversampling,
        w_support,
        w_oversampling,
        fov_l,
        fov_m,
        subgrid_frac,
        num_samples,
        target_err,
    )


def determine_n_shift(
    proj: GridProjection,
    fov_l: float,
    fov_m: float,
) -> float:
    """
    Determine optimal n shift

    This attempts to centre the given field of view such that the projection
    will have to cover minimal distance in n. Using the n_shift returned by
    this function increases the required w_step (and therefore reduces cost).

    :param proj: Image grid projection to assume. Image pixel size or n shift
        does not matter for the purpose of this function.
    :param fov_l: Size of imaged field of view on l axis, in direction cosines.
    :param fov_m: Size of imaged field of view on m axis, in direction cosines.
    """
    return float(Lib.sdp_gridder_determine_n_shift(proj, fov_l, fov_m))


def determine_w_step(
    proj: GridProjection,
    fov_l: float,
    fov_m: float,
    x_0: Optional[float] = None,
) -> float:
    """
    Determine a value for the w_step parameter.

    :param proj: Grid projection to use. Image pixel size doesn't matter
        for the purpose of this function.
    :param fov: Size of imaged field of view, in direction cosines.
    :param x_0: Scaling factor for fov_n; defaults to fov / theta.

    :return: An adequate value for w_step in units of wavelengths.
    """
    if not x_0:
        x_0 = 0.0
    return float(
        Lib.sdp_gridder_determine_w_step(
            proj,
            fov_l,
            fov_m,
            x_0,
        )
    )


def find_max_w_tower_height(
    grid_kernel: "GridderWtowerUVW",  # noqa: F821
    fov_l: float,
    fov_m: float,
    subgrid_frac: float = 2.0 / 3.0,
    num_samples: int = 3,
    target_err: Optional[float] = None,
    w_max: float = 0.0,
):
    """
    Find maximum w-tower height of a given configuration by trial-and-error.

    This matches the interface with the function in the notebook.

    :param grid_kernel: Gridder kernel to use for the evaluation.
    :param fov_l: Un-padded image field of view on l axis,
        in direction cosines.
    :param fov_m: Un-padded image field of view on m axis,
        in direction cosines.
    :param subgrid_frac: Fraction of sub-grid to use.
    :param num_samples: Number of sample points to test in u and v directions.
    :param target_err: Target error to use.
        If None, it is determined automatically.
    :param w_max: Maximum w to consider. Providing this sort of hint
        can speed finding the right height up considerably.

    :return: The maximum w-tower height in units of `grid_kernel.w_step`.
    """
    if not target_err:
        target_err = 0.0
    return Lib.sdp_gridder_determine_max_w_tower_height(
        grid_kernel.grid_projection,
        grid_kernel.subgrid_size,
        grid_kernel.w_step,
        w_max,
        grid_kernel.support,
        grid_kernel.oversampling,
        grid_kernel.w_support,
        grid_kernel.w_oversampling,
        fov_l,
        fov_m,
        subgrid_frac,
        num_samples,
        target_err,
    )


def make_kernel(window: numpy.ndarray, kernel: numpy.ndarray):
    """
    Convert image-space window function to oversampled kernel.

    This uses a DFT to do the transformation to Fourier space.
    The supplied input window function is 1-dimensional, with a shape
    of (support), and the output kernel is 2-dimensional, with a shape
    of (oversample + 1, support), and it must be sized appropriately on entry.

    :param window: Image-space window function in 1D.
    :param kernel: Oversampled output kernel in Fourier space.
    """
    Lib.sdp_gridder_make_kernel(Mem(window), Mem(kernel))


def make_pswf_kernel(support: int, kernel: numpy.ndarray):
    """
    Generate an oversampled kernel using PSWF window function.

    This uses a DFT to do the transformation to Fourier space.
    The output kernel is 2-dimensional, with a shape
    of (oversample + 1, support), and it must be sized appropriately on entry.

    :param support: Kernel support size.
    :param kernel: Oversampled output kernel in Fourier space.
    """
    Lib.sdp_gridder_make_pswf_kernel(support, Mem(kernel))


def make_w_pattern(proj: GridProjection, w_step: float) -> numpy.ndarray:
    """
    Generate w-pattern.

    This is the iDFT of a single visibility at (0, 0, w).

    :param proj: Image grid projection to assume.
    :param w_step: Distance between w-planes.
    :returns:
        Complex w-pattern output, dimensions ``(size_l, size_m)``.
    """
    w_pattern = numpy.empty((proj.size_l, proj.size_m), dtype=complex)
    Lib.sdp_gridder_make_w_pattern(
        proj,
        w_step,
        Mem(w_pattern),
    )
    return w_pattern


def rms_diff(array_a: numpy.ndarray, array_b: numpy.ndarray):
    """
    Returns the RMS of the difference between two 2D arrays: rms(a - b).

    The two arrays must be 2D and have the same shape.

    :param array_a: The first input array.
    :param array_b: The second input array.
    """
    return Lib.sdp_gridder_rms_diff(Mem(array_a), Mem(array_b))


def subgrid_add(
    grid: numpy.ndarray,
    offset_u: int,
    offset_v: int,
    subgrid: numpy.ndarray,
    factor: float = 1.0,
):
    """
    Add the supplied sub-grid to the grid.

    :param grid: Output grid.
    :param offset_u: Offset in u.
    :param offset_v: Offset in v.
    :param subgrid: Input sub-grid.
    :param factor:
        Factor by which to multiply elements of sub-grid before adding.
    """
    Lib.sdp_gridder_subgrid_add(
        Mem(grid), offset_u, offset_v, Mem(subgrid), factor
    )


def subgrid_cut_out(
    grid: numpy.ndarray,
    offset_u: int,
    offset_v: int,
    subgrid: numpy.ndarray,
):
    """
    Cut out a sub-grid from the supplied grid.

    :param grid: Input grid.
    :param offset_u: Offset in u.
    :param offset_v: Offset in v.
    :param subgrid: Output sub-grid.
    """
    Lib.sdp_gridder_subgrid_cut_out(
        Mem(grid), offset_u, offset_v, Mem(subgrid)
    )


def uvw_bounds_all(
    uvws: numpy.ndarray,
    freq0_hz: float,
    dfreq_hz: float,
    start_ch: numpy.ndarray,
    end_ch: numpy.ndarray,
):
    """
    Determine (scaled) min and max values in uvw coordinates.

    :param uvws:
        ``float[uvw_count, 3]`` UVW coordinates of visibilities (in m).
    :param freq0_hz: Frequency of first channel, in Hz.
    :param dfreq_hz: Channel width, in Hz.
    :param start_ch: First channel to degrid for every uvw.
    :param end_ch: Channel at which to stop degridding for every uvw.

    :return: A tuple of two 3-element lists
        containing minimum and maximum (u,v,w)-values: (uvw_min, uvw_max)
    """
    min_uvw = (ctypes.c_double * 3)(0.0, 0.0, 0.0)
    max_uvw = (ctypes.c_double * 3)(0.0, 0.0, 0.0)
    Lib.sdp_gridder_uvw_bounds_all(
        Mem(uvws),
        freq0_hz,
        dfreq_hz,
        Mem(start_ch),
        Mem(end_ch),
        min_uvw,
        max_uvw,
    )
    return (min_uvw, max_uvw)


Lib.wrap_func(
    "sdp_gridder_clamp_channels_single",
    restype=None,
    argtypes=[
        Mem.handle_type(),
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        Mem.handle_type(),
        Mem.handle_type(),
        ctypes.c_double,
        ctypes.c_double,
        Mem.handle_type(),
        Mem.handle_type(),
        ctypes.c_int64,
        ctypes.c_int64,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_clamp_channels_uv",
    restype=None,
    argtypes=[
        Mem.handle_type(),
        ctypes.c_double,
        ctypes.c_double,
        Mem.handle_type(),
        Mem.handle_type(),
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        Mem.handle_type(),
        Mem.handle_type(),
        ctypes.c_int64,
        ctypes.c_int64,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_determine_n_shift",
    restype=ctypes.c_double,
    argtypes=[
        GridProjection,
        ctypes.c_double,
        ctypes.c_double,
    ],
    check_errcode=False,
)

Lib.wrap_func(
    "sdp_gridder_determine_w_step",
    restype=ctypes.c_double,
    argtypes=[
        GridProjection,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
    ],
    check_errcode=False,
)

Lib.wrap_func(
    "sdp_gridder_determine_max_w_tower_height",
    restype=ctypes.c_int,
    argtypes=[
        GridProjection,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.c_double,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_make_kernel",
    restype=None,
    argtypes=[Mem.handle_type(), Mem.handle_type()],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_make_pswf_kernel",
    restype=None,
    argtypes=[ctypes.c_int, Mem.handle_type()],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_make_w_pattern",
    restype=None,
    argtypes=[
        GridProjection,
        ctypes.c_double,
        Mem.handle_type(),
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_rms_diff",
    restype=ctypes.c_double,
    argtypes=[
        Mem.handle_type(),
        Mem.handle_type(),
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_subgrid_add",
    restype=None,
    argtypes=[
        Mem.handle_type(),
        ctypes.c_int,
        ctypes.c_int,
        Mem.handle_type(),
        ctypes.c_double,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_subgrid_cut_out",
    restype=None,
    argtypes=[
        Mem.handle_type(),
        ctypes.c_int,
        ctypes.c_int,
        Mem.handle_type(),
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_uvw_bounds_all",
    restype=None,
    argtypes=[
        Mem.handle_type(),
        ctypes.c_double,
        ctypes.c_double,
        Mem.handle_type(),
        Mem.handle_type(),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ],
    check_errcode=True,
)
