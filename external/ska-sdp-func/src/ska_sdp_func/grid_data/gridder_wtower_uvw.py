# See the LICENSE file at the top-level directory of this distribution.
"""Module for (de)gridding functions using w-towers."""

import ctypes

import numpy

try:
    import cupy
except ImportError:
    cupy = None

from ..utility import Lib, Mem, StructWrapper
from .gridder_utils import GridProjection


# pylint: disable=too-many-public-methods
class GridderWtowerUVW(StructWrapper):
    """Uses w-towers / w-stacking for uvw (de)gridding.

    These functions are ported from the implementation provided
    in Peter Wortmann's subgrid_imaging Jupyter notebook.
    """

    def __init__(
        self,
        proj: GridProjection,
        subgrid_size: int,
        w_step: float,
        support: int,
        oversampling: int,
        w_support: int,
        w_oversampling: int,
        use_float: bool = False,
    ):
        """Create plan for w-towers (de)gridder.

        :param proj: Image grid projection to use
        :param image_size_m: Total image size in pixels on m axis.
        :param subgrid_size: Sub-grid size in pixels.
        :param theta_l: Total image size on l axis in direction cosines.
        :param theta_m: Total image size on m axis in direction cosines.
        :param w_step: Spacing between w-planes.
        :param shear_u: Shear parameter in u (use zero for no shear).
        :param shear_v: Shear parameter in v (use zero for no shear).
        :param support: Kernel support size in (u, v).
        :param oversampling: Oversampling factor for uv-kernel.
        :param w_support: Support size in w.
        :param w_oversampling: Oversampling factor for w-kernel.
        :param use_float: Use single precision internally (double otherwise).
        """
        create_args = (
            (
                Mem.MemType.SDP_MEM_COMPLEX_FLOAT
                if use_float
                else Mem.MemType.SDP_MEM_COMPLEX_DOUBLE
            ),
            proj,
            subgrid_size,
            w_step,
            support,
            oversampling,
            w_support,
            w_oversampling,
        )
        super().__init__(
            Lib.sdp_gridder_wtower_uvw_create,
            create_args,
            Lib.sdp_gridder_wtower_uvw_free,
        )

    def degrid(
        self,
        subgrid_image: numpy.ndarray,
        subgrid_offset_u: int,
        subgrid_offset_v: int,
        subgrid_offset_w: int,
        freq0_hz: float,
        dfreq_hz: float,
        uvws: numpy.ndarray,
        start_chs: numpy.ndarray,
        end_chs: numpy.ndarray,
        vis: numpy.ndarray,
        start_row: int = -1,
        end_row: int = -1,
    ):
        """
        .. deprecated:: 1.2.0
           Use :func:`degrid_subgrid` instead.

        Degrid visibilities using w-stacking/towers.

        The caller must ensure the output visibility array is sized correctly.

        :param subgrid_image: Fourier transformed subgrid to degrid from.
            Note that the subgrid could especially span the entire grid,
            in which case this could simply be the entire (corrected) image.
        :param subgrid_offset_u:
            Offset of subgrid centre relative to grid centre.
        :param subgrid_offset_v:
            Offset of subgrid centre relative to grid centre.
        :param subgrid_offset_w:
            Offset of subgrid centre relative to grid centre.
        :param freq0_hz: Frequency of first channel (Hz)
        :param dfreq_hz: Channel width (Hz)
        :param uvws: ``float[uvw_count, 3]``
            UVW coordinates of visibilities (in m)
        :param start_chs: ``int[uvw_count]``
            First channel to degrid for every uvw
        :param end_chs: ``int[uvw_count]``
            Channel at which to stop degridding for every uvw
        :param vis: ``complex[uvw_count, ch_count]`` Output visibilities
        :param start_row: Row (uvw index) at which to start processing data.
        :param end_row: Row (uvw index) at which to stop processing data
            (exclusive).
        """
        Lib.sdp_gridder_wtower_uvw_degrid(
            self,
            Mem(subgrid_image),
            subgrid_offset_u,
            subgrid_offset_v,
            subgrid_offset_w,
            freq0_hz,
            dfreq_hz,
            Mem(uvws),
            Mem(start_chs),
            Mem(end_chs),
            Mem(vis),
            start_row,
            end_row,
        )

    def degrid_subgrid(
        self,
        subgrid_image: numpy.ndarray,
        subgrid_offset: tuple[int, int, int],
        ch_count: int,
        freq0_hz: float,
        dfreq_hz: float,
        uvws: numpy.ndarray,
        start_chs: numpy.ndarray,
        end_chs: numpy.ndarray,
        vis: numpy.ndarray = None,
        start_row: int = -1,
        end_row: int = -1,
    ):
        """Degrid visibilities using w-stacking/towers.

        This matches the interface in the notebook version.

        If supplied, the caller must ensure the output visibility array is
        sized correctly; otherwise, it will be created and returned.

        :param subgrid_image: Fourier transformed subgrid to degrid from.
            Note that the subgrid could especially span the entire grid,
            in which case this could simply be the entire (corrected) image.
        :param subgrid_offset:
            Tuple of integers containing offset of subgrid in (u, v, w)
            relative to grid centre.
        :param ch_count: Channel count (determines size of array returned)
        :param freq0_hz: Frequency of first channel (Hz)
        :param dfreq_hz: Channel width (Hz)
        :param uvws: ``float[uvw_count, 3]``
            UVW coordinates of visibilities (in m)
        :param start_chs: ``int[uvw_count]``
            First channel to degrid for every uvw
        :param end_chs: ``int[uvw_count]``
            Channel at which to stop degridding for every uvw
        :param vis: ``complex[uvw_count, ch_count]`` Output visibilities
        :param start_row: Row (uvw index) at which to start processing data.
        :param end_row: Row (uvw index) at which to stop processing data
            (exclusive).
        """
        (subgrid_offset_u, subgrid_offset_v, subgrid_offset_w) = subgrid_offset
        return_vis = False
        if vis is None:
            dtype = subgrid_image.dtype
            if isinstance(subgrid_image[0, 0], numpy.floating):
                dtype = (subgrid_image[0, 0] * 1j).dtype
            if cupy is not None and isinstance(subgrid_image, cupy.ndarray):
                vis = cupy.zeros((uvws.shape[0], ch_count), dtype=dtype)
            else:
                vis = numpy.zeros((uvws.shape[0], ch_count), dtype=dtype)
            return_vis = True
        Lib.sdp_gridder_wtower_uvw_degrid(
            self,
            Mem(subgrid_image),
            subgrid_offset_u,
            subgrid_offset_v,
            subgrid_offset_w,
            freq0_hz,
            dfreq_hz,
            Mem(uvws),
            Mem(start_chs),
            Mem(end_chs),
            Mem(vis),
            start_row,
            end_row,
        )
        if return_vis:
            return vis
        return None

    def degrid_correct(
        self,
        facet: numpy.ndarray,
        facet_offset_l: int,
        facet_offset_m: int,
        w_offset: int = 0,
    ):
        """Do degrid correction to enable degridding from the FT of the image.

        :param facet: ``complex[facet_size,facet_size]`` Facet.
        :param facet_offset_l:
            Offset of facet centre relative to image centre.
        :param facet_offset_m:
            Offset of facet centre relative to image centre.
        :param w_offset:
            Offset in w, to allow for w-stacking.
        """
        Lib.sdp_gridder_wtower_uvw_degrid_correct(
            self, Mem(facet), facet_offset_l, facet_offset_m, w_offset
        )
        return facet

    def grid(
        self,
        vis: numpy.ndarray,
        uvw: numpy.ndarray,
        start_chs: numpy.ndarray,
        end_chs: numpy.ndarray,
        freq0_hz: float,
        dfreq_hz: float,
        subgrid_image: numpy.ndarray,
        subgrid_offset_u: int,
        subgrid_offset_v: int,
        subgrid_offset_w: int,
        start_row: int = -1,
        end_row: int = -1,
    ):
        """
        .. deprecated:: 1.2.0
           Use :func:`grid_subgrid` instead.

        Grid visibilities using w-stacking/towers.

        The caller must ensure the output subgrid_image is sized correctly.

        :param vis: ``complex[uvw_count, ch_count]`` Input visibilities
        :param uvw: ``float[uvw_count, 3]``
            UVW coordinates of visibilities (in m)
        :param start_chs: ``int[uvw_count]``
            First channel to grid for every uvw
        :param end_chs: ``int[uvw_count]``
            Channel at which to stop gridding for every uvw
        :param freq0_hz: Frequency of first channel (Hz)
        :param dfreq_hz: Channel width (Hz)
        :param subgrid_image: Fourier transformed subgrid to be gridded to.
            Note that the subgrid could especially span the entire grid,
            in which case this could simply be the entire (corrected) image.
        :param subgrid_offset_u:
            Offset of subgrid centre relative to grid centre.
        :param subgrid_offset_v:
            Offset of subgrid centre relative to grid centre.
        :param subgrid_offset_w:
            Offset of subgrid centre relative to grid centre.
        :param start_row: Row (uvw index) at which to start processing data.
        :param end_row: Row (uvw index) at which to stop processing data
            (exclusive).
        """
        Lib.sdp_gridder_wtower_uvw_grid(
            self,
            Mem(vis),
            Mem(uvw),
            Mem(start_chs),
            Mem(end_chs),
            freq0_hz,
            dfreq_hz,
            Mem(subgrid_image),
            subgrid_offset_u,
            subgrid_offset_v,
            subgrid_offset_w,
            start_row,
            end_row,
        )

    def grid_subgrid(
        self,
        vis: numpy.ndarray,
        uvw: numpy.ndarray,
        start_chs: numpy.ndarray,
        end_chs: numpy.ndarray,
        ch_count: int,
        freq0_hz: float,
        dfreq_hz: float,
        subgrid_image: numpy.ndarray,
        subgrid_offset: tuple[int, int, int],
        start_row: int = -1,
        end_row: int = -1,
    ):
        """Grid visibilities using w-stacking/towers.

        This matches the interface in the notebook version.

        The caller must ensure the output subgrid_image is sized correctly.

        :param vis: ``complex[uvw_count, ch_count]`` Input visibilities
        :param uvw: ``float[uvw_count, 3]``
            UVW coordinates of visibilities (in m)
        :param start_chs: ``int[uvw_count]``
            First channel to grid for every uvw
        :param end_chs: ``int[uvw_count]``
            Channel at which to stop gridding for every uvw
        :param ch_count: Channel count
        :param freq0_hz: Frequency of first channel (Hz)
        :param dfreq_hz: Channel width (Hz)
        :param subgrid_image: Fourier transformed subgrid to be gridded to.
            Note that the subgrid could especially span the entire grid,
            in which case this could simply be the entire (corrected) image.
        :param subgrid_offset:
            Tuple of integers containing offset of subgrid in (u, v, w)
            relative to grid centre.
        :param start_row: Row (uvw index) at which to start processing data.
        :param end_row: Row (uvw index) at which to stop processing data
            (exclusive).
        """
        (subgrid_offset_u, subgrid_offset_v, subgrid_offset_w) = subgrid_offset
        if ch_count and vis.shape[1] != ch_count:
            raise RuntimeError("Inconsistent channel dimensions")
        Lib.sdp_gridder_wtower_uvw_grid(
            self,
            Mem(vis),
            Mem(uvw),
            Mem(start_chs),
            Mem(end_chs),
            freq0_hz,
            dfreq_hz,
            Mem(subgrid_image),
            subgrid_offset_u,
            subgrid_offset_v,
            subgrid_offset_w,
            start_row,
            end_row,
        )

    def grid_correct(
        self,
        facet: numpy.ndarray,
        facet_offset_l: int,
        facet_offset_m: int,
        w_offset: int = 0,
    ):
        """Do grid correction after gridding.

        :param facet: ``complex[facet_size,facet_size]`` Facet.
        :param facet_offset_l:
            Offset of facet centre relative to image centre.
        :param facet_offset_m:
            Offset of facet centre relative to image centre.
        :param w_offset:
            Offset in w, to allow for w-stacking.
        """
        Lib.sdp_gridder_wtower_uvw_grid_correct(
            self, Mem(facet), facet_offset_l, facet_offset_m, w_offset
        )
        return facet

    @property
    def image_size_l(self):
        """
        Returns the image size on l axis.
        """
        return Lib.sdp_gridder_wtower_uvw_image_size_l(self)

    @property
    def image_size_m(self):
        """
        Returns the image size on m axis.
        """
        return Lib.sdp_gridder_wtower_uvw_image_size_m(self)

    @property
    def oversampling(self):
        """
        Returns the (u,v)-oversampling factor.
        """
        return Lib.sdp_gridder_wtower_uvw_oversampling(self)

    @property
    def shear_u(self):
        """
        Returns the shear factor in the u-dimension.
        """
        return Lib.sdp_gridder_wtower_uvw_shear_u(self)

    @property
    def shear_v(self):
        """
        Returns the shear factor in the v-dimension.
        """
        return Lib.sdp_gridder_wtower_uvw_shear_v(self)

    @property
    def subgrid_size(self):
        """
        Returns the sub-grid size.
        """
        return Lib.sdp_gridder_wtower_uvw_subgrid_size(self)

    @property
    def support(self):
        """
        Returns the kernel support size in (u, v).
        """
        return Lib.sdp_gridder_wtower_uvw_support(self)

    @property
    def theta_l(self):
        """
        Returns the padded field of view on l axis, in direction cosines.
        """
        return Lib.sdp_gridder_wtower_uvw_theta_l(self)

    @property
    def theta_m(self):
        """
        Returns the padded field of view on m axis, in direction cosines.
        """
        return Lib.sdp_gridder_wtower_uvw_theta_m(self)

    @property
    def shift_l(self):
        """
        Returns the l coordinate of the image centre.
        """
        return Lib.sdp_gridder_wtower_uvw_shift_l(self)

    @property
    def shift_m(self):
        """
        Returns the m coordinate of the image centre.
        """
        return Lib.sdp_gridder_wtower_uvw_shift_m(self)

    @property
    def shift_n(self):
        """
        Returns the n shift applied to phase centre in gridder.
        """
        return Lib.sdp_gridder_wtower_uvw_shift_n(self)

    @property
    def grid_projection(self):
        """
        Returns the image grid projection.
        """
        return GridProjection(
            self.image_size_l,
            self.image_size_m,
            self.theta_l,
            self.theta_m,
            self.shift_l,
            self.shift_m,
            self.shift_n,
            self.shear_u,
            self.shear_v,
        )

    @property
    def w_oversampling(self):
        """
        Returns the w-oversampling factor.
        """
        return Lib.sdp_gridder_wtower_uvw_w_oversampling(self)

    @property
    def w_step(self):
        """
        Returns the distance between w-layers.
        """
        return Lib.sdp_gridder_wtower_uvw_w_step(self)

    @property
    def w_support(self):
        """
        Returns the kernel support size in w.
        """
        return Lib.sdp_gridder_wtower_uvw_w_support(self)


Lib.wrap_func(
    "sdp_gridder_wtower_uvw_create",
    restype=GridderWtowerUVW.handle_type(),
    argtypes=[
        ctypes.c_int,
        GridProjection,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_degrid",
    restype=None,
    argtypes=[
        GridderWtowerUVW.handle_type(),
        Mem.handle_type(),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        Mem.handle_type(),
        Mem.handle_type(),
        Mem.handle_type(),
        Mem.handle_type(),
        ctypes.c_int64,
        ctypes.c_int64,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_degrid_correct",
    restype=None,
    argtypes=[
        GridderWtowerUVW.handle_type(),
        Mem.handle_type(),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_grid",
    restype=None,
    argtypes=[
        GridderWtowerUVW.handle_type(),
        Mem.handle_type(),
        Mem.handle_type(),
        Mem.handle_type(),
        Mem.handle_type(),
        ctypes.c_double,
        ctypes.c_double,
        Mem.handle_type(),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int64,
        ctypes.c_int64,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_grid_correct",
    restype=None,
    argtypes=[
        GridderWtowerUVW.handle_type(),
        Mem.handle_type(),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
    ],
    check_errcode=True,
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_free",
    restype=None,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_image_size_l",
    restype=ctypes.c_int,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_image_size_m",
    restype=ctypes.c_int,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_oversampling",
    restype=ctypes.c_int,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_shear_u",
    restype=ctypes.c_double,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_shear_v",
    restype=ctypes.c_double,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_subgrid_size",
    restype=ctypes.c_int,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_support",
    restype=ctypes.c_int,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_theta_l",
    restype=ctypes.c_double,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_theta_m",
    restype=ctypes.c_double,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_shift_l",
    restype=ctypes.c_double,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_shift_m",
    restype=ctypes.c_double,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_shift_n",
    restype=ctypes.c_double,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_w_oversampling",
    restype=ctypes.c_int,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_w_step",
    restype=ctypes.c_double,
    argtypes=[GridderWtowerUVW.handle_type()],
)

Lib.wrap_func(
    "sdp_gridder_wtower_uvw_w_support",
    restype=ctypes.c_int,
    argtypes=[GridderWtowerUVW.handle_type()],
)
