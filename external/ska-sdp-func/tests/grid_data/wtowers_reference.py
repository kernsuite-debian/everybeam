"""
W-towers Python reference implementation
"""

import math

import numpy
import scipy
from pylru import lrudecorator

C_0 = 299792458.0


def dft(flmn, uvws):
    return numpy.array(
        [
            numpy.sum(
                flmn[:, 0]
                * numpy.exp((-2.0j * numpy.pi) * numpy.dot(flmn[:, 1:], uvw.T))
            )
            for uvw in uvws
        ]
    )


def idft(vis, uvws, lmns):
    return numpy.array(
        [
            numpy.sum(
                vis * numpy.exp((2.0j * numpy.pi) * numpy.dot(lmn, uvws.T))
            )
            for lmn in lmns
        ]
    )


def fft(a):
    if len(a.shape) == 2:
        return numpy.fft.fftshift(numpy.fft.fft2(numpy.fft.ifftshift(a)))
    else:
        return numpy.fft.fftshift(numpy.fft.fft(numpy.fft.ifftshift(a)))


def ifft(a):
    if len(a.shape) == 2:
        return numpy.fft.fftshift(numpy.fft.ifft2(numpy.fft.ifftshift(a)))
    else:
        return numpy.fft.fftshift(numpy.fft.ifft(numpy.fft.ifftshift(a)))


def lm_to_n(d_l, d_m, h_u, h_v):
    """
    Find location on sky sphere

    Incoming coordinates are assumed to already be transformed
    :param d_l, d_m: Horizontal / vertical sky coordinates
    :param h_u, h_v: Horizontal / vertical shear factors
    :returns: d_n, the coordinate towards the phase centre
    """

    # Easy case
    if h_u == 0 and h_v == 0:
        p = 1 - d_l * d_l - d_m * d_m
        return numpy.where(p < 0, -1, numpy.sqrt(p) - 1)

    # Sheared case
    hul_hvm_1 = h_u * d_l + h_v * d_m - 1  # = -1 with h_u=h_v=0
    hu2_hv2_1 = h_u * h_u + h_v * h_v + 1  # = 1 with h_u=h_v=0

    # Outside sky sphere?
    p = hul_hvm_1 * hul_hvm_1 - hu2_hv2_1 * (d_l * d_l + d_m * d_m)
    return numpy.where(p < 0, -1, (numpy.sqrt(p) + hul_hvm_1) / hu2_hv2_1)


def zero_line(m_prime, shear_u, shear_v):
    """
    Determine sheared l' position of unsheared l=0 given sheared m'

    This will generally curve a bit outwards the more shear_u is set,
    and slightly faster/slower depending on shear_v. It is in practice
    fairly subtle.

    Calculation works the same if determining sheared m' for m=0 given
    sheared l'.

    :param m_prime: Sheared m position
    :param shear_u, shear_v: Horizontal / vertical shear factors
    :returns: (l', n') tuple
    """

    # The sky sphere / shear equations assuming l=0 are:
    #   m' = m + shear_v n,  n = sqrt(1 - m^2) - 1
    # We can solve this for m:
    if shear_v == 0:
        m = m_prime
    else:
        p = 1 - 2 * m_prime * shear_v - m_prime * m_prime
        if p < 0:
            # Outside of sky sphere...
            return (0, -1)
        m = (m_prime + shear_v - shear_v * math.sqrt(p)) / (
            shear_v * shear_v + 1
        )

    # Now we can calculate n and l' = shear_u n
    n = math.sqrt(1 - m * m) - 1
    return (shear_u * n, n)


def determine_n_range(fov_l, fov_m, shift_l, shift_m, shear_u, shear_v):
    """
    Calculate the n range of an image on the sky sphere

    Typically, this just means determine the n coordinates of the image
    corners. However, for the maximum things get a bit more complicated,
    as the

    :param d_l, d_m: Horizontal / vertical sky coordinates
    :param h_u, h_v: Horizontal / vertical shear factors

    """

    # Minimum and maximum l/m
    min_l = shift_l - fov_l / 2
    max_l = shift_l + fov_l / 2
    min_m = shift_m - fov_m / 2
    max_m = shift_m + fov_m / 2

    # Determine n in the corners
    n1 = lm_to_n(min_l, min_m, shear_u, shear_v)
    n2 = lm_to_n(min_l, max_m, shear_u, shear_v)
    n3 = lm_to_n(max_l, min_m, shear_u, shear_v)
    n4 = lm_to_n(max_l, max_m, shear_u, shear_v)

    # Minimum is relatively straightforward to calculate: Even with skews,
    # the minimum n always appears in one of the corners. Maximum we can
    # also start this way, but need further checks.
    n_min = min(n1, n2, n3, n4)
    n_max = max(n1, n2, n3, n4)

    # It is easy to check whether the maximum is in in the image: That's
    # exactly the phase centre, and we can detect that because it isn't moved
    # by shears.
    if min_l <= 0 and max_l >= 0 and min_m <= 0 and max_m >= 0:
        n_max = 0

    else:

        # Edges are a bit trickier. We can be relatively confident (?) that
        # the maximum is going to have either l=0 or m=0. But this refers to
        # *unsheared* coordinates, so we need to figure out whether those
        # intersect our edges. Note that here we only check whether the
        # horizontal zero-line intersects the vertical edges, and vice-versa...
        # But because the zero-line is curved, it is not impossible for e.g.
        # the horizontal zero-edge to intersect a horizontal edge of the field
        # of view. We *slightly* overestimate the n range for that reason below
        min_m_l, min_m_n = zero_line(min_m, shear_u, shear_v)
        max_m_l, max_m_n = zero_line(max_m, shear_u, shear_v)
        min_l_m, min_l_n = zero_line(min_l, shear_v, shear_u)
        max_l_m, max_l_n = zero_line(max_l, shear_v, shear_u)
        assert abs(lm_to_n(min_m_l, min_m, shear_u, shear_v) - min_m_n) < 1e-10
        assert abs(lm_to_n(max_m_l, max_m, shear_u, shear_v) - max_m_n) < 1e-10
        assert abs(lm_to_n(min_l, min_l_m, shear_u, shear_v) - min_l_n) < 1e-10
        assert abs(lm_to_n(max_l, max_l_m, shear_u, shear_v) - max_l_n) < 1e-10

        # Zero-line overlapping horizontally or vertically? Note that this
        # check is overestimating a bit on purpose in order to when in doubt
        # over- instead of under-estimate the n range.
        if min_l < max(min_m_l, max_m_l) and max_l > min(min_m_l, max_m_l):
            n_max = max(n_max, min_m_n, max_m_n)
        if min_m < max(min_l_m, max_l_m) and max_m > min(min_l_m, max_l_m):
            n_max = max(n_max, min_l_n, max_l_n)

    return n_min, n_max


def image_to_flmn(image, theta, h_u, h_v):
    """
    Convert image into list of sources

    :param image: Image, assumed to be at centre of sky sphere
    :param theta:
        Size of image in (l,m) coordinate system (i.e. directional cosines)
    :param h_u, h_v: Horizontal / vertical shear factors
    :returns: List of (flux, l, m, n) tuples
    """
    result = []
    image_size_l = image.shape[0]
    image_size_m = image.shape[1]
    for il, im in zip(*numpy.where(image != 0)):
        d_l = (il - image_size_l // 2) * theta / image_size_l
        d_m = (im - image_size_m // 2) * theta / image_size_m
        assert image[il, im] != 0
        result.append(
            (numpy.real(image[il, im]), d_l, d_m, lm_to_n(d_l, d_m, h_u, h_v))
        )
    return numpy.array(result)


def shift_uvw(uvw, offsets, theta, w_step=0):
    return uvw - numpy.array(offsets) * [1 / theta, 1 / theta, w_step]


def clamp_channels(uvw, freq0, dfreq, start_ch, end_ch, min_uvw, max_uvw):
    """
    Clamp channels for a particular uvw position

    Restricts a channel range such that all visibilities lie in the given
    uvw bounding box. Adapted from:
    https://gitlab.com/ska-telescope/sdp/ska-sdp-exec-iotest/-/blob/proc-func-refactor/src/grid.c?ref_type=heads#L464

    :param uvw: UVW position (in meters)
    :param freq0: Frequency of first channel
    :param dfreq: Channel width
    :param start_ch, end_ch: Channel range to clamp (excluding end!)
    :param min_uvw: Minimum values for u,v,w (inclusive)
    :param max_uvw: Maximum values for u,v,w (exclusive)
    :returns: Clamped (start_ch, end_ch) or (0,0) if no channels overlap
    """

    for _u, _min, _max in zip(uvw, min_uvw, max_uvw):
        u0 = freq0 * _u / C_0
        du = dfreq * _u / C_0

        # We want to calculate (_min-u0)/du and (_max-u0)/du below,
        # but that has a chance of overflowing integers. So here we
        # "smartly" calculate lower bounds for du to make this safe.
        eta = max(abs(_min - u0), abs(_max - u0)) / 2147483645.0

        # Note the symmetry below: we get precisely the same expression
        # for maximum and minimum, however start_ch is inclusive but
        # end_ch is exclusive. This means that two calls to
        # clamp_channels where any min_uvw is equal to any max_uvw will
        # never return overlapping channel ranges.
        if du > eta:
            start_ch = max(start_ch, int(math.ceil((_min - u0) / du)))
            end_ch = min(end_ch, int(math.ceil((_max - u0) / du)))
        elif du < -eta:
            start_ch = max(start_ch, int(math.ceil((_max - u0) / du)))
            end_ch = min(end_ch, int(math.ceil((_min - u0) / du)))
        else:
            # Assume _u = u0, which makes this a binary decision:
            # Does the range include u0 or not? Also let's be careful
            # just in case somebody puts a subgrid boundary right at u0.
            if _min > u0 or _max <= u0:
                return (0, 0)

    if end_ch <= start_ch:
        return (0, 0)
    return (start_ch, end_ch)


def uvw_bounds(uvw, freq0, dfreq, start_ch, end_ch):
    """
    Determine UVW bound

    "Inverse" to clamp_channels, which would return start_ch/end_ch such
    that uvw_bounds are strictly smaller than provided

    :param uvw: UVW position (in meters)
    :param freq0: Frequency of first channel
    :param dfreq: Channel width
    :param start_ch, end_ch: Channel range
    :returns: (min_uvw, max_uvw) tuple
    """

    # Meaninless if all channels are "masked"
    if start_ch >= end_ch:
        return (
            [math.inf, math.inf, math.inf],
            [-math.inf, -math.inf, -math.inf],
        )

    # Go through u/v/w coordinates sequentially (slow!)
    uvw_min = []
    uvw_max = []
    for _u in uvw:
        u0 = freq0 * _u / C_0
        du = dfreq * _u / C_0
        if _u >= 0:
            uvw_min.append(u0 + start_ch * du)
            uvw_max.append(u0 + (end_ch - 1) * du)
        else:
            uvw_max.append(u0 + start_ch * du)
            uvw_min.append(u0 + (end_ch - 1) * du)

    return (uvw_min, uvw_max)


def uvw_bounds_all(uvws, freq0, dfreq, start_chs, end_chs):

    uvw_min = numpy.array([math.inf, math.inf, math.inf])
    uvw_max = numpy.array([-math.inf, -math.inf, -math.inf])

    for uvw, start_ch, end_ch in zip(uvws, start_chs, end_chs):
        if start_ch >= end_ch:
            continue
        uvw_min2, uvw_max2 = uvw_bounds(uvw, freq0, dfreq, start_ch, end_ch)
        uvw_min = numpy.minimum(uvw_min, uvw_min2)
        uvw_max = numpy.maximum(uvw_max, uvw_max2)

    return (uvw_min, uvw_max)


def make_pswf(support, size):
    pswf = scipy.special.pro_ang1(
        0,
        0,
        numpy.pi * support / 2,
        numpy.arange(-size // 2, size // 2) / size * 2,
    )[0]
    if size % 2 == 0:
        pswf[0] = 1e-15
    return pswf


def make_pswf_n_direct(w_support, size, theta, w_step, h_u, h_v):

    # Generate function values we want to sample
    ns_scaled = (
        2
        * w_step
        * image_to_flmn(numpy.ones((size, size)), theta, h_u, h_v)[:, 3]
    )
    ns_scaled[ns_scaled < -1] = 0.99

    # Identify unique values of n, sample function for them
    ns_unique, ns_index = numpy.unique(ns_scaled, return_inverse=True)
    pswf_n_values = scipy.special.pro_ang1(
        0, 0, numpy.pi * w_support / 2, ns_unique
    )[0]

    # Broadcast
    pswf_n = numpy.zeros(size * size)
    pswf_n = pswf_n_values[ns_index]
    return pswf_n.reshape(size, size)


def make_pswf_n(w_support, size, theta, w_step, h_u, h_v):

    # Generate function
    SIZE_LIMIT = 256
    pswf_1 = make_pswf_n_direct(
        w_support, min(size, SIZE_LIMIT), theta, w_step, h_u, h_v
    )

    # Interpolate, if needed
    if size < SIZE_LIMIT:
        return pswf_1
    else:
        return ifft(grid_pad(fft(pswf_1), size)).real


def make_kernel(window, support, oversampling):
    """
    Convert image-space window function to oversampled kernel.

    The painfully inefficient way. This could be done much better using FFT.
    """

    # We don't actually use n (w=0), so we can use theta=1 and h_u=h_v=0
    flmns = image_to_flmn(window[:, numpy.newaxis], 1, 0, 0)
    vr_us = numpy.array(
        [(u, 0, 0) for u in numpy.arange(-support // 2, support // 2, 1)]
    )
    return [
        dft(flmns, vr_us + [-du / oversampling, 0, 0]).real.reshape(support)
        / support
        for du in range(-oversampling, 1)
    ]


def make_kernel_fft(window, support, oversampling):
    """
    Convert image-space window function to oversampled kernel, using FFT

    This does not give *exactly* the same result as the direct Fourier
    transformation method, and is therefore less precise in practice. But it is
    much, much faster to calculate...
    """

    # Pad window function to size of support*oversampling
    padded_size = support * oversampling
    window_padded = numpy.zeros(padded_size)
    window_padded[
        padded_size // 2 - support // 2 : padded_size // 2 + support // 2
    ] = window[:: window.shape[0] // support]

    # Convert into kernel
    kernel = (
        fft(window_padded).real.reshape(support, oversampling).T[::-1]
        / support
    )

    # Add last kernel (first one, flipped)
    return numpy.vstack([kernel, kernel[:1, ::-1]])


@lrudecorator(100)
def make_pswf_kernel(support, vr_size, oversampling):
    return make_kernel(make_pswf(support, vr_size), vr_size, oversampling)


def make_w_pattern(subgrid_size, theta, shear_u, shear_v, w_step):
    subgrid_pattern = numpy.ones((subgrid_size, subgrid_size), dtype=complex)
    subgrid_image_flmns = image_to_flmn(
        subgrid_pattern, theta, shear_u, shear_v
    )
    w_pattern = idft(
        numpy.array([1]),
        numpy.array([[0, 0, w_step]]),
        subgrid_image_flmns[:, 1:],
    )
    return w_pattern.reshape(subgrid_size, subgrid_size)


def make_wstacking_pattern(
    image_size: int,
    theta: float,
    w_step: float,
    shear_u: float,
    shear_v: float,
):
    # Generate w-pattern for whole image. In a "real" implementation we would
    # likely not do this (do not want to keep image-sized objects in memory!)
    # and instead generate the pattern on-the-fly in (de)grid_correct
    # (we should assume that grid correction is applied rarely enough that it
    #  won't matter too much for performance there)
    grid_pattern = numpy.ones((image_size, image_size))
    grid_image_flmns = image_to_flmn(grid_pattern, theta, shear_u, shear_v)
    img_w_pattern = idft(
        numpy.array([1]),
        numpy.array([[0, 0, w_step]]),
        grid_image_flmns[:, 1:],
    )
    return img_w_pattern.reshape(image_size, image_size)


def w_stacking_correct(
    facet: numpy.ndarray,
    img_w_pattern: numpy.ndarray,
    image_size: int,
    facet_offset_l: int,
    facet_offset_m: int,
    w_offset: int,
    inverse: bool,
):
    # Apply usual correction
    if w_offset == 0:
        return facet

    # Determine w-pattern portion that applies to facet
    left = image_size // 2 - facet.shape[0] // 2
    right = image_size // 2 + facet.shape[0] // 2
    img_w = numpy.roll(
        img_w_pattern**w_offset,
        (-facet_offset_l, -facet_offset_m),
        axis=(0, 1),
    )
    if not inverse:
        return facet / img_w[left:right, left:right]
    else:
        return facet * img_w[left:right, left:right]


def flatten_uvws_wl(
    ch_count: int,
    freq0: float,
    dfreq: float,
    uvws: numpy.ndarray,
    start_chs: numpy.ndarray,
    end_chs: numpy.ndarray,
):
    """
    Flatten UVWs, convert into wavelengths and put relative to subgrid centre.

    Useful for Python implementations, not a good idea for performance.
    """
    uvws_count = numpy.sum(end_chs - start_chs)
    uvws_out = numpy.empty((uvws_count, 3))

    pos = 0
    for uvw, start_ch, end_ch in zip(uvws, start_chs, end_chs):
        if start_ch >= end_ch:
            continue
        assert start_ch >= 0
        assert end_ch <= ch_count

        # Scale + shift UVWs
        count = end_ch - start_ch
        uvw_scaled = numpy.vstack(
            [
                uvw * ((freq0 + dfreq * ch) / C_0)
                for ch in range(start_ch, end_ch)
            ]
        )
        uvws_out[pos : pos + count] = uvw_scaled
        pos += count

    assert pos == uvws_count
    return uvws_out


class DFTGridKernel:
    """
    Uses discrete Fourier transformation and PSWF for subgrid (de)gridding

    Very inefficient, but as accurate as one can be
    """

    def __init__(
        self,
        image_size: int,
        subgrid_size: int,
        theta: float,
        w_step: float,
        shear_u: float,
        shear_v: float,
        support: int,
    ):

        # Image / subgrid setup. We assume that some gridding kernels might
        # need to know the subgrid size in advance (e.g. to prepare cached
        # w-kernels)
        self.image_size = image_size
        self.subgrid_size = subgrid_size
        self.theta = theta
        self.w_step = w_step  # not currently used
        self.shear_u = shear_u
        self.shear_v = shear_v
        self.support = support

        # Processing function plan / common parameters
        self.pswf = make_pswf(support, image_size)


class LocalGridKernel(DFTGridKernel):
    """
    Grids from local grid regions instead of the entire subgrid

    Somewhat more efficient than full DFT, but still needs to do
    a local FFT + DFT per visibility.
    """

    def __init__(
        self,
        image_size: int,
        subgrid_size: int,
        theta: float,
        w_step: float,
        shear_u: float,
        shear_v: float,
        support: int,
        vr_size: int,
    ):
        super().__init__(
            image_size, subgrid_size, theta, w_step, shear_u, shear_v, support
        )
        self.vr_size = vr_size


class WtowerGridKernel(LocalGridKernel):
    """
    Uses w-towers / w-stacking for gridding
    """

    def __init__(
        self,
        image_size: int,
        subgrid_size: int,
        theta: float,
        w_step: float,
        shear_u: float,
        shear_v: float,
        support: int,
        vr_size: int,
    ):

        super().__init__(
            image_size,
            subgrid_size,
            theta,
            w_step,
            shear_u,
            shear_v,
            support,
            vr_size,
        )
        self.w_step = w_step

        # Generate w-pattern. This is the iDFT of a sole visibility at (0,0,w).
        # Our plan is roughly to convolve in uvw space by a delta function
        # to move the grid in w.
        self.w_pattern = make_w_pattern(
            subgrid_size, theta, shear_u, shear_v, w_step
        )


class WtowerUVGridKernel(WtowerGridKernel):
    """
    Uses w-towers and separable UV kernel.
    Remaining w is applied using small-scale FFT.
    """

    def __init__(
        self,
        image_size: int,
        subgrid_size: int,
        theta: float,
        w_step: float,
        shear_u: float,
        shear_v: float,
        support: int,
        vr_size: int,
        oversampling: int,
    ):

        super().__init__(
            image_size,
            subgrid_size,
            theta,
            w_step,
            shear_u,
            shear_v,
            support,
            vr_size,
        )
        self.oversampling = oversampling

        # Generate convolution kernel
        self._uv_kernel = make_pswf_kernel(support, vr_size, oversampling)


class WtowerUVWGridKernel(WtowerUVGridKernel):
    """
    Uses w-towers / w-stacking for uvw gridding
    """

    def __init__(
        self,
        image_size: int,
        subgrid_size: int,
        theta: float,
        w_step: float,
        shear_u: float,
        shear_v: float,
        support: int,
        oversampling: int,
        w_support: int,
        w_oversampling: int,
    ):

        # We now hard-code the visibility region size to the (uv) support
        # size - no need to increase it any more for dealing with w
        super().__init__(
            image_size,
            subgrid_size,
            theta,
            w_step,
            shear_u,
            shear_v,
            support,
            support,
            oversampling,
        )
        self.w_oversampling = w_oversampling
        self.w_support = w_support

        # Generate oversampled w convolution kernel
        self._w_kernel = make_pswf_kernel(w_support, w_support, w_oversampling)

        # Generate PSWF window function on n-axis (projected on lm)
        self.pswf_n = make_pswf_n(
            w_support, image_size, theta, w_step, shear_u, shear_v
        )

    def degrid_correct(
        self,
        facet: numpy.ndarray,
        facet_offset_l: int,
        facet_offset_m: int,
    ):
        """
        Do degrid correction to enable degridding from the FT of the image

        :param facet: ``complex[facet_size,facet_size]`` Input facet
        :param facet_offset_l, facet_offset_m:
            Offset of facet centre relative to image centre
        :returns: Corrected image facet
        """

        # Determine PSWF portions that apply to facet
        left = self.image_size // 2 - facet.shape[0] // 2
        right = self.image_size // 2 + facet.shape[0] // 2
        pswf_l = numpy.roll(self.pswf, -facet_offset_l)
        pswf_l = pswf_l[left:right]
        pswf_m = numpy.roll(self.pswf, -facet_offset_m)
        pswf_m = pswf_m[left:right]
        pswf_n = numpy.roll(
            self.pswf_n, (-facet_offset_l, -facet_offset_m), axis=(0, 1)
        )
        pswf_n = pswf_n[left:right, left:right]

        # Apply
        return (
            facet
            / pswf_l[:, numpy.newaxis]
            / pswf_m[numpy.newaxis, :]
            / pswf_n
        )

    def grid_correct(
        self,
        facet: numpy.ndarray,
        facet_offset_l: int,
        facet_offset_m: int,
    ):
        """
        Do grid correction after gridding

        :param facet: ``complex[facet_size,facet_size]``
            Facet data resulting from gridding
        :param facet_offset_l, facet_offset_m:
            Offset of facet centre relative to image centre
        :returns: Corrected image facet
        """

        # Determine PSWF portions that apply to facet
        left = self.image_size // 2 - facet.shape[0] // 2
        right = self.image_size // 2 + facet.shape[0] // 2
        pswf_l = numpy.roll(self.pswf, -facet_offset_l)
        pswf_l = pswf_l[left:right]
        pswf_m = numpy.roll(self.pswf, -facet_offset_m)
        pswf_m = pswf_m[left:right]
        pswf_n = numpy.roll(
            self.pswf_n, (-facet_offset_l, -facet_offset_m), axis=(0, 1)
        )
        pswf_n = pswf_n[left:right, left:right]

        # Apply
        return (
            facet
            / pswf_l[:, numpy.newaxis]
            / pswf_m[numpy.newaxis, :]
            / pswf_n
        )

    def degrid_subgrid(
        self,
        subgrid_image: numpy.ndarray,
        subgrid_offsets,
        ch_count: int,
        freq0: float,
        dfreq: float,
        uvws: numpy.ndarray,
        start_chs: numpy.ndarray,
        end_chs: numpy.ndarray,
    ):
        """
        Degrid visibilities

        :param subgrid_image: Fourier transformed subgrid to degrid from.
            Note that the subgrid could especially span the entire grid,
            in which case this could simply be the entire (corrected) image.
        :param subgrid_offsets:
            Tuple of integers containing offset of subgrid in (u, v, w)
            relative to grid centre.
        :param ch_count: Channel count (determines size of array returned)
        :param freq0: Frequency of first channel (Hz)
        :param dfreq: Channel width (Hz)
        :param uvws: ``float[uvw_count, 3]``
            UVW coordinates of vibilities (in m)
        :param start_chs: ``int[uvw_count]``
            First channel to degrid for every uvw
        :param end_chs: ``int[uvw_count]``
            Channel at which to stop degridding for every uvw
        :returns: ``complex[uvw_count, ch_count]`` Visibilities
        """

        # Determine w-range
        uvw_min, uvw_max = uvw_bounds_all(
            uvws, freq0, dfreq, start_chs, end_chs
        )

        # Get subgrid at first w-plane
        eta = 1e-5
        first_w_plane = (
            int(
                numpy.floor(
                    uvw_min[2] / self.w_step
                    + 1 / self.w_oversampling / 2
                    - eta
                )
            )
            - subgrid_offsets[2]
            + 1
        )
        last_w_plane = (
            int(
                numpy.floor(
                    uvw_max[2] / self.w_step
                    + 1 / self.w_oversampling / 2
                    + eta
                )
            )
            - subgrid_offsets[2]
            + 1
        )

        # First w-plane we need to generate is support/2 below the first one
        # with visibilities.
        w_subgrid_image = subgrid_image / self.w_pattern ** (
            first_w_plane - self.w_support // 2
        )
        subgrids = numpy.empty(
            (self.w_support, self.subgrid_size, self.subgrid_size),
            dtype=complex,
        )
        for i in range(self.w_support):
            subgrids[i] = fft(w_subgrid_image)
            w_subgrid_image /= self.w_pattern

        # Create array to return
        uvw_count = uvws.shape[0]
        vis_out = numpy.zeros((uvw_count, ch_count), dtype=complex)
        for w_plane in range(first_w_plane, last_w_plane + 1):

            # Move to next w-plane
            if w_plane != first_w_plane:
                # Shift subgrids, add new w-plane
                subgrids[:-1] = subgrids[1:]
                subgrids[-1] = fft(w_subgrid_image)
                w_subgrid_image /= self.w_pattern

            for i, (uvw, start_ch, end_ch) in enumerate(
                zip(uvws, start_chs, end_chs)
            ):

                # Skip if there's no visibility to degrid
                if start_ch >= end_ch:
                    continue
                assert start_ch >= 0
                assert end_ch <= ch_count

                # Select only visibilities on this w-plane. Add a bit of
                # margin in u/v to prevent single visibilities falling off.
                min_uvw = [
                    uvw_min[0] - 1,
                    uvw_min[1] - 1,
                    (w_plane + subgrid_offsets[2] - 1) * self.w_step
                    - self.w_step / 2 / self.w_oversampling,
                ]
                max_uvw = [
                    uvw_max[0] + 1,
                    uvw_max[1] + 1,
                    (w_plane + subgrid_offsets[2]) * self.w_step
                    - self.w_step / 2 / self.w_oversampling,
                ]
                start_ch, end_ch = clamp_channels(
                    uvw, freq0, dfreq, start_ch, end_ch, min_uvw, max_uvw
                )
                if start_ch >= end_ch:
                    continue

                # Scale + shift UVWs
                uvw_stretched = numpy.vstack(
                    [
                        uvw * ((freq0 + dfreq * ch) / C_0)
                        for ch in range(ch_count)
                    ]
                )
                uvw_shifted = shift_uvw(
                    uvw_stretched, subgrid_offsets, self.theta, self.w_step
                )
                uvw_shifted -= [0, 0, (w_plane - 1) * self.w_step]

                # Bounds check.
                duvw = uvw * dfreq / C_0
                half_subgrid = self.subgrid_size // 2
                u_min = numpy.floor(
                    self.theta * (uvw_shifted[0][0] + start_ch * duvw[0])
                )
                u_max = numpy.ceil(
                    self.theta * (uvw_shifted[0][0] + (end_ch - 1) * duvw[0])
                )
                v_min = numpy.floor(
                    self.theta * (uvw_shifted[0][1] + start_ch * duvw[1])
                )
                v_max = numpy.ceil(
                    self.theta * (uvw_shifted[0][1] + (end_ch - 1) * duvw[1])
                )
                if (
                    u_min < -half_subgrid
                    or u_max >= half_subgrid
                    or v_min < -half_subgrid
                    or v_max >= half_subgrid
                ):
                    continue

                self._degrid_vis_uvw(
                    vis_out[i][start_ch:end_ch],
                    uvw_shifted[start_ch:end_ch],
                    subgrids,
                    i,
                )

        return vis_out

    def grid_subgrid(
        self,
        vis: numpy.ndarray,
        uvws: numpy.ndarray,
        start_chs: numpy.ndarray,
        end_chs: numpy.ndarray,
        ch_count: int,
        freq0: float,
        dfreq: float,
        subgrid_image: numpy.ndarray,
        subgrid_offsets,
    ):
        """
        Grid visibilities using w-stacking/towers.

        :param vis: ``complex[uvw_count, ch_count]`` Input visibilities
        :param uvws: ``float[uvw_count, 3]``
            UVW coordinates of vibilities (in m)
        :param start_chs: ``int[uvw_count]``
            First channel to degrid for every uvw
        :param end_chs: ``int[uvw_count]``
            Channel at which to stop degridding for every uvw
        :param ch_count: Channel count (determines size of array returned)
        :param freq0: Frequency of first channel (Hz)
        :param dfreq: Channel width (Hz)
        :param subgrid_image: Fourier transformed subgrid to be gridded to.
            Note that the subgrid could especially span the entire grid,
            in which case this could simply be the entire (corrected) image.
        :param subgrid_offsets:
            Tuple of integers containing offset of subgrid in (u, v, w)
            relative to grid centre.
        """

        # Determine w-range
        uvw_min, uvw_max = uvw_bounds_all(
            uvws, freq0, dfreq, start_chs, end_chs
        )
        eta = 1e-5
        first_w_plane = (
            int(
                numpy.floor(
                    uvw_min[2] / self.w_step
                    + 1 / self.w_oversampling / 2
                    - eta
                )
            )
            - subgrid_offsets[2]
            + 1
        )
        last_w_plane = (
            int(
                numpy.floor(
                    uvw_max[2] / self.w_step
                    + 1 / self.w_oversampling / 2
                    + eta
                )
            )
            - subgrid_offsets[2]
            + 1
        )

        # Create subgrid image and subgrids to accumulate on
        w_subgrid_image = numpy.zeros_like(subgrid_image)
        subgrids = numpy.zeros(
            (self.w_support, self.subgrid_size, self.subgrid_size),
            dtype=complex,
        )

        # Iterate over w-planes
        for w_plane in range(first_w_plane, last_w_plane + 1):

            # Move to next w-plane
            if w_plane != first_w_plane:

                # Accumulate zero-th subgrid, shift, clear upper subgrid
                w_subgrid_image /= self.w_pattern
                w_subgrid_image += ifft(subgrids[0])
                subgrids[:-1] = subgrids[1:]
                subgrids[-1] = 0

            # Make subgrid for gridding visibilities to
            for i, (uvw, start_ch, end_ch) in enumerate(
                zip(uvws, start_chs, end_chs)
            ):

                # Skip if there's no visibility to degrid
                if start_ch >= end_ch:
                    continue
                assert start_ch >= 0
                assert end_ch <= ch_count

                # Select only visibilities on this w-plane. Add a bit of
                # margin in u/v to prevent single visibilities falling off.
                min_uvw = [
                    uvw_min[0] - 1,
                    uvw_min[1] - 1,
                    (w_plane + subgrid_offsets[2] - 1) * self.w_step
                    - self.w_step / 2 / self.w_oversampling,
                ]
                max_uvw = [
                    uvw_max[0] + 1,
                    uvw_max[1] + 1,
                    (w_plane + subgrid_offsets[2]) * self.w_step
                    - self.w_step / 2 / self.w_oversampling,
                ]
                start_ch, end_ch = clamp_channels(
                    uvw, freq0, dfreq, start_ch, end_ch, min_uvw, max_uvw
                )
                if start_ch >= end_ch:
                    continue

                # Scale + shift UVWs
                uvw_scaled = numpy.vstack(
                    [
                        uvw * ((freq0 + dfreq * ch) / C_0)
                        for ch in range(ch_count)
                    ]
                )
                uvw_shifted = shift_uvw(
                    uvw_scaled, subgrid_offsets, self.theta, self.w_step
                )
                uvw_shifted -= [0, 0, (w_plane - 1) * self.w_step]

                # Bounds check.
                duvw = uvw * dfreq / C_0
                half_subgrid = self.subgrid_size // 2
                u_min = numpy.floor(
                    self.theta * (uvw_shifted[0][0] + start_ch * duvw[0])
                )
                u_max = numpy.ceil(
                    self.theta * (uvw_shifted[0][0] + (end_ch - 1) * duvw[0])
                )
                v_min = numpy.floor(
                    self.theta * (uvw_shifted[0][1] + start_ch * duvw[1])
                )
                v_max = numpy.ceil(
                    self.theta * (uvw_shifted[0][1] + (end_ch - 1) * duvw[1])
                )
                if (
                    u_min < -half_subgrid
                    or u_max >= half_subgrid
                    or v_min < -half_subgrid
                    or v_max >= half_subgrid
                ):
                    continue

                # Grid local visibilities
                self._grid_vis_uvw(
                    vis[i][start_ch:end_ch],
                    uvw_shifted[start_ch:end_ch],
                    subgrids,
                )

        # Accumulate remaining data from subgrids
        for i in range(self.w_support):
            w_subgrid_image /= self.w_pattern
            w_subgrid_image += ifft(subgrids[i])

        # Return updated subgrid image
        subgrid_image += (
            w_subgrid_image
            * self.w_pattern ** (last_w_plane + self.w_support // 2 - 1)
            * self.subgrid_size**2
        )

    def _degrid_vis_uvw(self, vis_out, uvw_shifted, subgrids, i_row):

        # Degrid visibilities
        theta_ov = self.theta * self.oversampling
        w_step_ov = 1 / self.w_step * self.w_oversampling
        half_sg_size_ov = (
            self.subgrid_size // 2 - self.vr_size / 2 + 1
        ) * self.oversampling
        for j, (u, v, w) in enumerate(uvw_shifted):

            # Determine top-left corner of grid region centred approximately
            # on visibility in oversampled coordinates (this is subgrid-local,
            # so should be safe for overflows)
            iu0_ov = int(numpy.round(u * theta_ov + half_sg_size_ov))
            iv0_ov = int(numpy.round(v * theta_ov + half_sg_size_ov))
            iw0_ov = int(numpy.round(w * w_step_ov))
            iu0 = iu0_ov // self.oversampling
            iv0 = iv0_ov // self.oversampling

            # Determine which kernel to use.
            u_off = iu0_ov % self.oversampling
            v_off = iv0_ov % self.oversampling
            w_off = min(max(0, iw0_ov), self.w_oversampling - 1)

            if iu0 < 0 or iv0 < 0 or u_off < 0 or v_off < 0 or w_off < 0:
                print(
                    "Negative index encountered in Python version! "
                    f"i_row = {i_row}, iu0 = {iu0}, iv0 = {iv0} "
                    f"u_off = {u_off}, v_off = {v_off}, w_off = {w_off} "
                    f"u = {u}, v = {v}, w = {w}, "
                    f"theta_ov = {theta_ov}, "
                    f"half_sg_size_ov = {half_sg_size_ov}"
                )

            # Get grid region in image space, convolve
            vis_region = subgrids[
                :, iu0 : iu0 + self.vr_size, iv0 : iv0 + self.vr_size
            ]
            u_factor = self._uv_kernel[u_off]
            v_factor = self._uv_kernel[v_off]
            w_factor = self._w_kernel[w_off]
            u_factor = u_factor[numpy.newaxis, :, numpy.newaxis]
            v_factor = v_factor[numpy.newaxis, numpy.newaxis, :]
            w_factor = w_factor[
                :, numpy.newaxis, numpy.newaxis
            ]  # w is outermost axis here!

            # Degrid visibility - without additional FFTs this time!
            vis_out[j] = numpy.sum(vis_region * u_factor * v_factor * w_factor)

    def _grid_vis_uvw(self, vis, uvw_shifted, subgrids):

        # Grid visibilities
        theta_ov = self.theta * self.oversampling
        w_step_ov = 1 / self.w_step * self.w_oversampling
        half_sg_size_ov = (
            self.subgrid_size // 2 - self.vr_size / 2 + 1
        ) * self.oversampling
        for j, (u, v, w) in enumerate(uvw_shifted):

            # Determine top-left corner of grid region centred approximately
            # on visibility in oversampled coordinates (this is subgrid-local,
            # so should be safe for overflows)
            iu0_ov = int(numpy.round(u * theta_ov + half_sg_size_ov))
            iv0_ov = int(numpy.round(v * theta_ov + half_sg_size_ov))
            iw0_ov = int(numpy.round(w * w_step_ov))
            iu0 = iu0_ov // self.oversampling
            iv0 = iv0_ov // self.oversampling
            iw0_ov = min(max(0, iw0_ov), self.w_oversampling - 1)

            # Get grid region in image space, convolve
            u_factor = self._uv_kernel[iu0_ov % self.oversampling]
            v_factor = self._uv_kernel[iv0_ov % self.oversampling]
            w_factor = self._w_kernel[iw0_ov]
            u_factor = u_factor[numpy.newaxis, :, numpy.newaxis]
            v_factor = v_factor[numpy.newaxis, numpy.newaxis, :]
            w_factor = w_factor[
                :, numpy.newaxis, numpy.newaxis
            ]  # w is outermost axis here!

            # Grid visibility. The convolution above now covers
            # all required offsets
            subgrids[
                :, iu0 : iu0 + self.vr_size, iv0 : iv0 + self.vr_size
            ] += (vis[j] * u_factor * v_factor * w_factor)


class WtowerUVWGridKernelWStack(WtowerUVWGridKernel):
    """
    Uses w-towers / w-stacking for uvw gridding
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.img_w_pattern = make_wstacking_pattern(
            self.image_size,
            self.theta,
            self.w_step,
            self.shear_u,
            self.shear_v,
        )

    def degrid_correct(
        self,
        facet: numpy.ndarray,
        facet_offset_l: int,
        facet_offset_m: int,
        w_offset: int = 0,
    ):
        return w_stacking_correct(
            super().degrid_correct(facet, facet_offset_l, facet_offset_m),
            self.img_w_pattern,
            self.image_size,
            facet_offset_l,
            facet_offset_m,
            w_offset,
            False,
        )

    def grid_correct(
        self,
        facet: numpy.ndarray,
        facet_offset_l: int,
        facet_offset_m: int,
        w_offset: int = 0,
    ):
        return w_stacking_correct(
            super().grid_correct(facet, facet_offset_l, facet_offset_m),
            self.img_w_pattern,
            self.image_size,
            facet_offset_l,
            facet_offset_m,
            w_offset,
            True,
        )


def clamp_channels_single(us, freq0, dfreq, start_chs, end_chs, _min, _max):
    """
    Clamp channels for a array of positions

    Restricts a channel range such that all visibilities lie in the given
    bounding

    :param us: positions (in meters)
    :param freq0: Frequency of first channel
    :param dfreq: Channel width
    :param start_chs, end_chs: Channel range to clamp (excluding end!)
    :param _min: Minimum values for position (inclusive)
    :param _max: Maximum values for position (exclusive)
    :returns: Clamped (start_chs, end_chs) or (0,0) if no channels overlap
    """

    # Determine mask for positions far enough away from zero
    # not to trigger integer overflows (see clamp_channels)
    u0 = us * (freq0 / C_0)
    du = us * (dfreq / C_0)
    eta = numpy.maximum(abs(_min - u0), abs(_max - u0)) / 2147483645.0
    mask = numpy.abs(du) > eta

    # Clamp non-zero positions
    masked_u0 = u0[mask]
    masked_du = du[mask]
    mins = numpy.ceil((_min - masked_u0) / masked_du).astype(int)
    maxs = numpy.ceil((_max - masked_u0) / masked_du).astype(int)
    positive_mask = masked_du > 0
    start_chs = numpy.array(start_chs)
    end_chs = numpy.array(end_chs)
    start_chs[mask] = numpy.maximum(
        start_chs[mask], numpy.where(positive_mask, mins, maxs)
    )
    end_chs[mask] = numpy.minimum(
        end_chs[mask], numpy.where(positive_mask, maxs, mins)
    )

    # Clamp zero positions if range doesn't include them
    if not mask.all():
        in_range_mask = ~mask & ((_min > u0) | (_max <= u0))
        start_chs[in_range_mask] = 0
        end_chs[in_range_mask] = 0

    # Normalise, return
    end_chs = numpy.maximum(end_chs, start_chs)
    return (start_chs, end_chs)


def shift_grid(grid, idu, idv):
    return numpy.roll(numpy.roll(grid, -idu, 0), -idv, 1)


def subgrid_cut_out(grid, subgrid_size):
    image_size = grid.shape[0]
    assert grid.shape[1] == image_size
    start = image_size // 2 - subgrid_size // 2
    end = image_size // 2 + (subgrid_size + 1) // 2
    return grid[start:end, start:end]


def grid_pad(subgrid, image_size):  # inverse to subgrid_cut_out
    grid = numpy.zeros((image_size, image_size), dtype=complex)
    # slightly tricky - we are using the fact that subgrid_cut_out returns
    # a slice of "grid"
    factor = (image_size / subgrid.shape[0]) ** 2
    subgrid_cut_out(grid, subgrid.shape[0])[:] = subgrid * factor
    return grid


def worst_case_image(image_size: int, theta: float, fov: float):
    # Make sources / image with source in corners of fov. Make sure it doesn't
    # divide the subgrid size equally (then there's a good chance we're
    # operating on-grid, and therefore not actually testing the window
    # function)
    fov_edge = int(image_size / theta * fov / 2)
    while image_size % fov_edge == 0:
        fov_edge -= 1
    image = numpy.zeros((image_size, image_size), dtype=float)

    # Put sources into corners, careful not to generate actual
    # symmetries
    image[image_size // 2 + fov_edge, image_size // 2 + fov_edge] = 0.3
    image[image_size // 2 - fov_edge, image_size // 2 - fov_edge] = 0.2
    image[image_size // 2 + fov_edge, image_size // 2 - fov_edge - 1] = 0.3
    image[image_size // 2 - fov_edge - 1, image_size // 2 + fov_edge] = 0.2

    return image


def find_gridder_accuracy(
    grid_kernel,
    fov: float,
    subgrid_frac: float = 2 / 3,
    num_samples: int = 3,
    w: float = 0,
):

    image_size = grid_kernel.image_size
    subgrid_size = grid_kernel.subgrid_size
    theta = grid_kernel.theta
    shear_u = grid_kernel.shear_u
    shear_v = grid_kernel.shear_v

    # Make image
    image = worst_case_image(image_size, theta, fov)
    sources_lmn = image_to_flmn(image, theta, shear_u, shear_v)

    # Apply correction, extract subgrid
    image = grid_kernel.degrid_correct(image, 0, 0)
    subgrid_image = ifft(subgrid_cut_out(fft(image), subgrid_size))

    # Determine error at random points with w=0 and u,v less than
    # subgrid_size/3 distance from centre (optimal w-tower size -
    # we assume that this is always greater than any support the
    # gridding kernel might need, so we can see it as included)
    uvs = numpy.linspace(
        -subgrid_size * subgrid_frac / theta / 2,
        subgrid_size * subgrid_frac / theta / 2,
        num_samples,
    )
    us, vs = numpy.meshgrid(uvs, uvs)
    uvws = numpy.array([(u, v, w) for u, v in zip(us.flatten(), vs.flatten())])

    # Test gridder at these points
    result = grid_kernel.degrid_subgrid(
        subgrid_image,
        (0, 0, 0),
        1,
        C_0,
        C_0,
        uvws,
        numpy.zeros(len(uvws), dtype=numpy.int32),
        numpy.ones(len(uvws), dtype=numpy.int32),
    )
    ref = dft(sources_lmn, uvws)

    # Calculate root mean square error
    return numpy.sqrt(numpy.mean(numpy.abs(result[:, 0] - ref) ** 2))


def find_max_w_tower_height(
    grid_kernel,
    fov: float,
    subgrid_frac: float = 2 / 3,
    num_samples: int = 3,
    target_err: float = None,
):

    # If no target error is specified, default to twice the error at w=0
    if target_err is None:
        target_err = (
            find_gridder_accuracy(
                grid_kernel,
                fov,
                subgrid_frac=subgrid_frac,
                num_samples=num_samples,
                w=0,
            )
            * 2
        )

    # Start a simple binary search
    iw = 1
    diw = 1
    accelerate = True
    while True:

        # Determine error
        err = find_gridder_accuracy(
            grid_kernel,
            fov,
            subgrid_frac=subgrid_frac,
            num_samples=num_samples,
            w=iw * grid_kernel.w_step,
        )

        # Below? Advance. Above? Go back
        if err < target_err:
            if accelerate:
                diw *= 2
            elif diw > 1:
                diw //= 2
            else:
                return 2 * iw
            iw += diw
        elif diw > 1:
            diw //= 2
            iw -= diw
            accelerate = False
        else:
            return 2 * (iw - 1)


def degrid_all(
    image,
    ch_count,
    freq0,
    dfreq,
    uvw,
    kernel,
    subgrid_frac,
    w_tower_height,
    verbose: bool = False,
):
    # Assume we're using all visibilities
    start_chs = numpy.zeros(len(uvw), dtype=numpy.int32)
    end_chs = ch_count * numpy.ones(len(uvw), dtype=numpy.int32)

    # Determine effective size of subgrids and w-tower height
    # (both depend critically on how much we want to "use" of the subgrid)
    eff_sg_size = int(numpy.floor(kernel.subgrid_size * subgrid_frac))
    eff_sg_distance = eff_sg_size / kernel.theta
    w_stack_distance = w_tower_height * kernel.w_step

    # Determine (maximum) number of subgrids and w-stacking planes needed
    eta = 1e-5
    uvw_min, uvw_max = uvw_bounds_all(uvw, freq0, dfreq, start_chs, end_chs)
    min_iu = int(numpy.floor(uvw_min[0] / eff_sg_distance + 0.5 - eta))
    max_iu = int(numpy.floor(uvw_max[0] / eff_sg_distance + 0.5 + eta))
    min_iv = int(numpy.floor(uvw_min[1] / eff_sg_distance + 0.5 - eta))
    max_iv = int(numpy.floor(uvw_max[1] / eff_sg_distance + 0.5 + eta))
    min_iw = int(numpy.floor(uvw_min[2] / w_stack_distance + 0.5 - eta))
    max_iw = int(numpy.floor(uvw_max[2] / w_stack_distance + 0.5 + eta))

    vis = numpy.zeros((len(uvw), ch_count), dtype=complex)
    vis_count = 0
    for iw in range(min_iw, max_iw + 1):

        # Select visibilities on w-plane
        start_chs_w, end_chs_w = clamp_channels_single(
            uvw[:, 2],
            freq0,
            dfreq,
            start_chs,
            end_chs,
            iw * w_stack_distance - w_stack_distance / 2,
            (iw + 1) * w_stack_distance - w_stack_distance / 2,
        )
        if numpy.sum(end_chs_w - start_chs_w) == 0:
            continue

        # Do image correction / w-stacking
        image_corrected = kernel.degrid_correct(
            image, 0, 0, iw * w_tower_height
        )
        grid = fft(image_corrected)

        for iu in range(min_iu, max_iu + 1):

            # Select visibilities in column
            start_chs_u, end_chs_u = clamp_channels_single(
                uvw[:, 0],
                freq0,
                dfreq,
                start_chs_w,
                end_chs_w,
                iu * eff_sg_distance - eff_sg_distance / 2,
                (iu + 1) * eff_sg_distance - eff_sg_distance / 2,
            )
            if numpy.sum(end_chs_u - start_chs_u) == 0:
                continue
            expected_vis_count = vis_count + numpy.sum(end_chs_u - start_chs_u)
            for iv in range(min_iv, max_iv + 1):

                # Select visibilities in subgrid
                start_chs_v, end_chs_v = clamp_channels_single(
                    uvw[:, 1],
                    freq0,
                    dfreq,
                    start_chs_u,
                    end_chs_u,
                    iv * eff_sg_distance - eff_sg_distance / 2,
                    (iv + 1) * eff_sg_distance - eff_sg_distance / 2,
                )
                num_vis = numpy.sum(end_chs_v - start_chs_v)
                if num_vis == 0:
                    continue
                if verbose:
                    print(f"subgrid {iu}/{iv}/{iw}: {num_vis} visibilities")

                # Prepare subgrid
                subgrid_image = ifft(
                    subgrid_cut_out(
                        shift_grid(grid, iu * eff_sg_size, iv * eff_sg_size),
                        kernel.subgrid_size,
                    )
                )

                # Degrid visibilities. Small optimisation: Only pass in
                # baselines and time steps where there's actually visibilities
                # (reduces overhead)
                mask = end_chs_v > start_chs_v
                vis[mask] += kernel.degrid_subgrid(
                    subgrid_image,
                    (iu * eff_sg_size, iv * eff_sg_size, iw * w_tower_height),
                    ch_count,
                    freq0,
                    dfreq,
                    uvw[mask],
                    start_chs_v[mask],
                    end_chs_v[mask],
                )

                vis_count += numpy.sum(end_chs_v - start_chs_v)
            assert vis_count == expected_vis_count
    assert vis_count == len(uvw) * ch_count
    return vis


def grid_all(
    vis,
    ch_count,
    freq0,
    dfreq,
    uvw,
    kernel,
    subgrid_frac,
    w_tower_height,
    verbose: bool = False,
):
    # Assume we're using all visibilities
    start_chs = numpy.zeros(len(uvw), dtype=numpy.int32)
    end_chs = ch_count * numpy.ones(len(uvw), dtype=numpy.int32)

    # Determine effective size of subgrids and w-tower height
    # (both depend critically on how much we want to "use" of the subgrid)
    eff_sg_size = int(numpy.floor(kernel.subgrid_size * subgrid_frac))
    eff_sg_distance = eff_sg_size / kernel.theta
    w_stack_distance = w_tower_height * kernel.w_step

    # Determine (maximum) number of subgrids and w-stacking planes needed
    eta = 1e-5
    uvw_min, uvw_max = uvw_bounds_all(uvw, freq0, dfreq, start_chs, end_chs)
    min_iu = int(numpy.floor(uvw_min[0] / eff_sg_distance + 0.5 - eta))
    max_iu = int(numpy.floor(uvw_max[0] / eff_sg_distance + 0.5 + eta))
    min_iv = int(numpy.floor(uvw_min[1] / eff_sg_distance + 0.5 - eta))
    max_iv = int(numpy.floor(uvw_max[1] / eff_sg_distance + 0.5 + eta))
    min_iw = int(numpy.floor(uvw_min[2] / w_stack_distance + 0.5 - eta))
    max_iw = int(numpy.floor(uvw_max[2] / w_stack_distance + 0.5 + eta))

    image = numpy.zeros((kernel.image_size, kernel.image_size), dtype=complex)
    vis_count = 0
    for iw in range(min_iw, max_iw + 1):

        # Select visibilities on w-plane
        start_chs_w, end_chs_w = clamp_channels_single(
            uvw[:, 2],
            freq0,
            dfreq,
            start_chs,
            end_chs,
            iw * w_stack_distance - w_stack_distance / 2,
            (iw + 1) * w_stack_distance - w_stack_distance / 2,
        )
        if numpy.sum(end_chs_w - start_chs_w) == 0:
            continue

        grid = numpy.zeros(
            (kernel.image_size, kernel.image_size), dtype=complex
        )
        for iu in range(min_iu, max_iu + 1):

            # Select visibilities in column
            start_chs_u, end_chs_u = clamp_channels_single(
                uvw[:, 0],
                freq0,
                dfreq,
                start_chs_w,
                end_chs_w,
                iu * eff_sg_distance - eff_sg_distance / 2,
                (iu + 1) * eff_sg_distance - eff_sg_distance / 2,
            )
            if numpy.sum(end_chs_u - start_chs_u) == 0:
                continue
            expected_vis_count = vis_count + numpy.sum(end_chs_u - start_chs_u)
            for iv in range(min_iv, max_iv + 1):

                # Select visibilities in subgrid
                start_chs_v, end_chs_v = clamp_channels_single(
                    uvw[:, 1],
                    freq0,
                    dfreq,
                    start_chs_u,
                    end_chs_u,
                    iv * eff_sg_distance - eff_sg_distance / 2,
                    (iv + 1) * eff_sg_distance - eff_sg_distance / 2,
                )
                num_vis = numpy.sum(end_chs_v - start_chs_v)
                if num_vis == 0:
                    continue
                if verbose:
                    print(f"subgrid {iu}/{iv}/{iw}: {num_vis} visibilities")

                # Grid visibilities. Again small optimisation: Only pass in
                # baselines and time steps where there's actually visibilities
                # (reduces overhead)
                mask = end_chs_v > start_chs_v
                subgrid_image = numpy.zeros(
                    (kernel.subgrid_size, kernel.subgrid_size), dtype=complex
                )
                kernel.grid_subgrid(
                    vis[mask],
                    uvw[mask],
                    start_chs_v[mask],
                    end_chs_v[mask],
                    ch_count,
                    freq0,
                    dfreq,
                    subgrid_image,
                    (iu * eff_sg_size, iv * eff_sg_size, iw * w_tower_height),
                )

                # Add to grid
                grid += shift_grid(
                    grid_pad(fft(subgrid_image), kernel.image_size),
                    -iu * eff_sg_size,
                    -iv * eff_sg_size,
                )
                vis_count += numpy.sum(end_chs_v - start_chs_v)
            assert vis_count == expected_vis_count

        # Do image correction / w-stacking
        image += kernel.grid_correct(ifft(grid), 0, 0, iw * w_tower_height)

    assert vis_count == len(uvw) * ch_count
    return image
