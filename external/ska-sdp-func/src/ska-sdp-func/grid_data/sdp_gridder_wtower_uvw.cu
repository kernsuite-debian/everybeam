/* See the LICENSE file at the top-level directory of this distribution. */

#include <thrust/complex.h>

#include "ska-sdp-func/grid_data/sdp_gridder_clamp_channels.h"
#include "ska-sdp-func/utility/sdp_cuda_atomics.h"
#include "ska-sdp-func/utility/sdp_device_wrapper.h"
#include "ska-sdp-func/utility/sdp_mem_view.h"

using thrust::complex;


template<typename VIS_TYPE>
SDP_INLINE
static VIS_TYPE phase_rotate_phasor(
        double shift_l,
        double shift_m,
        double shift_n,
        double uu,
        double vv,
        double ww
)
{
    typedef typename VIS_TYPE::value_type num_t;
    const double dot =
            uu * shift_l +
            vv * shift_m +
            ww * shift_n;
    // Use fmod to reduce range to ensure accuracy with single
    // precision visibilities
    const num_t phase = 2.0 * M_PI * static_cast<num_t>(fmod(dot, 1.0));
    return VIS_TYPE { std::cos(phase), std::sin(phase) };
}


template<typename SUBGRID_TYPE, typename UVW_TYPE, typename VIS_TYPE>
__global__ void sdp_gridder_wtower_degrid(
        const sdp_MemViewGpu<const SUBGRID_TYPE, 3> subgrids, // internal data
        const int w_plane,
        const int subgrid_offset_u,
        const int subgrid_offset_v,
        const int subgrid_offset_w,
        const double freq0_hz,
        const double dfreq_hz,
        const int64_t start_row,
        const int64_t end_row,
        const sdp_MemViewGpu<const UVW_TYPE, 2> uvws, // external data
        const sdp_MemViewGpu<const int, 1> start_chs, // external data
        const sdp_MemViewGpu<const int, 1> end_chs, // external data
        const double* const __restrict__ uv_kernel, // internal data
        const double* const __restrict__ w_kernel, // internal data
        const int subgrid_size,
        const int support,
        const int w_support,
        const int oversample,
        const int w_oversample,
        const double theta_l,
        const double theta_m,
        const double w_step,
        const double shift_l,
        const double shift_m,
        const double shift_n,
        sdp_MemViewGpu<VIS_TYPE, 2> vis // external data
)
{
    const int64_t i_row = blockDim.x * blockIdx.x + threadIdx.x + start_row;
    const int64_t num_uvw = uvws.shape[0];
    if (i_row >= end_row || i_row >= num_uvw) return;

    // Each row contains visibilities for all channels.
    // Skip if there's no visibility to degrid.
    int64_t start_ch = start_chs(i_row), end_ch = end_chs(i_row);
    if (start_ch >= end_ch) return;

    // Select only visibilities on this w-plane.
    const UVW_TYPE uvw[] = {uvws(i_row, 0), uvws(i_row, 1), uvws(i_row, 2)};
    const double min_w = (w_plane + subgrid_offset_w - 1) * w_step
            - w_step / 2 / w_oversample;
    const double max_w = (w_plane + subgrid_offset_w) * w_step
            - w_step / 2 / w_oversample;
    sdp_gridder_clamp_channels_inline(
            uvw[2], freq0_hz, dfreq_hz, &start_ch, &end_ch, min_w, max_w
    );

    // Check number of visibilities to degrid
    const int64_t chs = end_ch - start_ch;
    if (chs <= 0) return;

    // Scale UVWs.
    const double s_uvw0 = (freq0_hz + start_ch * dfreq_hz) / C_0;
    const double s_duvw = dfreq_hz / C_0;
    double uvw0[] = {uvw[0] * s_uvw0, uvw[1] * s_uvw0, uvw[2] * s_uvw0};
    const double duvw[] = {
        uvw[0] * s_duvw, uvw[1] * s_duvw, uvw[2] * s_duvw
    };

    // Calculate phase rotation phasors
    const VIS_TYPE phasor0 = phase_rotate_phasor<VIS_TYPE>(
            shift_l, shift_m, shift_n, -uvw0[0], -uvw0[1], -uvw0[2]
    );
    const VIS_TYPE dphasor = phase_rotate_phasor<VIS_TYPE>(
            shift_l, shift_m, shift_n, -duvw[0], -duvw[1], -duvw[2]
    );

    // Apply offset (make relative to subgrid centre)
    uvw0[0] -= subgrid_offset_u / theta_l;
    uvw0[1] -= subgrid_offset_v / theta_m;
    uvw0[2] -= ((subgrid_offset_w + w_plane - 1) * w_step);

    const int half_subgrid = subgrid_size / 2;
    const double theta_l_ov = theta_l * oversample;
    const double theta_m_ov = theta_m * oversample;
    const double w_step_ov = 1.0 / w_step * w_oversample;
    const int half_sg_size_ov = (half_subgrid - support / 2 + 1) * oversample;

    // Bounds check.
    const double u_min = floor(theta_l * (uvw0[0] + start_ch * duvw[0]));
    const double u_max = ceil(theta_l * (uvw0[0] + (end_ch - 1) * duvw[0]));
    const double v_min = floor(theta_m * (uvw0[1] + start_ch * duvw[1]));
    const double v_max = ceil(theta_m * (uvw0[1] + (end_ch - 1) * duvw[1]));
    if (u_min < -half_subgrid || u_max >= half_subgrid ||
            v_min < -half_subgrid || v_max >= half_subgrid)
    {
        return;
    }

    // Loop over selected channels.
    VIS_TYPE phasor = phasor0;
    for (int64_t c = 0; c < chs; c++, phasor *= dphasor)
    {
        const double u = uvw0[0] + c * duvw[0];
        const double v = uvw0[1] + c * duvw[1];
        const double w = uvw0[2] + c * duvw[2];

        // Determine top-left corner of grid region centred approximately
        // on visibility in oversampled coordinates (this is subgrid-local,
        // so should be safe for overflows).
        const int iu0_ov = int(round(u * theta_l_ov)) + half_sg_size_ov;
        const int iv0_ov = int(round(v * theta_m_ov)) + half_sg_size_ov;
        const int iw0_ov = int(round(w * w_step_ov));
        const int iu0 = iu0_ov / oversample;
        const int iv0 = iv0_ov / oversample;

        // Determine which kernel to use.
        const int u_off = (iu0_ov % oversample) * support;
        const int v_off = (iv0_ov % oversample) * support;
        const int w_off = MIN(MAX(iw0_ov, 0), w_oversample - 1) * w_support;

        // Degrid visibility.
        SUBGRID_TYPE local_vis = (SUBGRID_TYPE) 0;
        for (int iw = 0; iw < w_support; ++iw)
        {
            const double kern_w = w_kernel[w_off + iw];
            for (int iu = 0; iu < support; ++iu)
            {
                const double kern_wu = kern_w * uv_kernel[u_off + iu];
                const int ix_u = iu0 + iu;
                for (int iv = 0; iv < support; ++iv)
                {
                    const double kern_wuv = kern_wu * uv_kernel[v_off + iv];
                    const int ix_v = iv0 + iv;
                    local_vis +=
                            ((SUBGRID_TYPE) kern_wuv *
                            subgrids(iw, ix_u, ix_v));
                }
            }
        }
        vis(i_row, c + start_ch) += phasor * (VIS_TYPE) local_vis;
    }
}


template<typename SUBGRID_TYPE, typename UVW_TYPE, typename VIS_TYPE>
__global__ void sdp_gridder_wtower_grid(
        sdp_MemViewGpu<SUBGRID_TYPE, 3> subgrids, // internal data
        const int w_plane,
        const int subgrid_offset_u,
        const int subgrid_offset_v,
        const int subgrid_offset_w,
        const double freq0_hz,
        const double dfreq_hz,
        const int64_t start_row,
        const int64_t end_row,
        const sdp_MemViewGpu<const UVW_TYPE, 2> uvws, // external data
        const sdp_MemViewGpu<const int, 1> start_chs, // external data
        const sdp_MemViewGpu<const int, 1> end_chs, // external data
        const double* const __restrict__ uv_kernel, // internal data
        const double* const __restrict__ w_kernel, // internal data
        const int subgrid_size,
        const int support,
        const int w_support,
        const int oversample,
        const int w_oversample,
        const double theta_l,
        const double theta_m,
        const double w_step,
        const double shift_l,
        const double shift_m,
        const double shift_n,
        const sdp_MemViewGpu<const VIS_TYPE, 2> vis // external data
)
{
    typedef typename SUBGRID_TYPE::value_type SG_VAL_TYPE;
    const int64_t i_row = blockDim.x * blockIdx.x + threadIdx.x + start_row;
    const int64_t num_uvw = uvws.shape[0];
    if (i_row >= end_row || i_row >= num_uvw) return;

    // Each row contains visibilities for all channels.
    // Skip if there's no visibility to degrid.
    int64_t start_ch = start_chs(i_row), end_ch = end_chs(i_row);
    if (start_ch >= end_ch) return;

    // Select only visibilities on this w-plane.
    const UVW_TYPE uvw[] = {uvws(i_row, 0), uvws(i_row, 1), uvws(i_row, 2)};
    const double min_w = (w_plane + subgrid_offset_w - 1) * w_step
            - w_step / 2 / w_oversample;
    const double max_w = (w_plane + subgrid_offset_w) * w_step
            - w_step / 2 / w_oversample;
    sdp_gridder_clamp_channels_inline(
            uvw[2], freq0_hz, dfreq_hz, &start_ch, &end_ch, min_w, max_w
    );

    // Check number of visibilities to degrid
    const int64_t chs = end_ch - start_ch;
    if (chs <= 0) return;

    // Scale UVWs.
    const double s_uvw0 = (freq0_hz + start_ch * dfreq_hz) / C_0;
    const double s_duvw = dfreq_hz / C_0;
    double uvw0[] = {uvw[0] * s_uvw0, uvw[1] * s_uvw0, uvw[2] * s_uvw0};
    const double duvw[] = {
        uvw[0] * s_duvw, uvw[1] * s_duvw, uvw[2] * s_duvw
    };

    // Calculate phase rotation phasors
    const VIS_TYPE phasor0 = phase_rotate_phasor<VIS_TYPE>(
            shift_l, shift_m, shift_n, uvw0[0], uvw0[1], uvw0[2]
    );
    const VIS_TYPE dphasor = phase_rotate_phasor<VIS_TYPE>(
            shift_l, shift_m, shift_n, duvw[0], duvw[1], duvw[2]
    );

    // Apply offset (make relative to subgrid centre)
    uvw0[0] -= subgrid_offset_u / theta_l;
    uvw0[1] -= subgrid_offset_v / theta_m;
    uvw0[2] -= ((subgrid_offset_w + w_plane - 1) * w_step);

    const int half_subgrid = subgrid_size / 2;
    const double theta_l_ov = theta_l * oversample;
    const double theta_m_ov = theta_m * oversample;
    const double w_step_ov = 1.0 / w_step * w_oversample;
    const int half_sg_size_ov = (half_subgrid - support / 2 + 1) * oversample;

    // Bounds check.
    const double u_min = floor(theta_l * (uvw0[0] + start_ch * duvw[0]));
    const double u_max = ceil(theta_l * (uvw0[0] + (end_ch - 1) * duvw[0]));
    const double v_min = floor(theta_m * (uvw0[1] + start_ch * duvw[1]));
    const double v_max = ceil(theta_m * (uvw0[1] + (end_ch - 1) * duvw[1]));
    if (u_min < -half_subgrid || u_max >= half_subgrid ||
            v_min < -half_subgrid || v_max >= half_subgrid)
    {
        return;
    }

    // Loop over selected channels.
    VIS_TYPE phasor = phasor0;
    for (int64_t c = 0; c < chs; c++, phasor *= dphasor)
    {
        const double u = uvw0[0] + c * duvw[0];
        const double v = uvw0[1] + c * duvw[1];
        const double w = uvw0[2] + c * duvw[2];

        // Determine top-left corner of grid region centred approximately
        // on visibility in oversampled coordinates (this is subgrid-local,
        // so should be safe for overflows).
        const int iu0_ov = int(round(u * theta_l_ov)) + half_sg_size_ov;
        const int iv0_ov = int(round(v * theta_m_ov)) + half_sg_size_ov;
        const int iw0_ov = int(round(w * w_step_ov));
        const int iu0 = iu0_ov / oversample;
        const int iv0 = iv0_ov / oversample;

        // Determine which kernel to use.
        const int u_off = (iu0_ov % oversample) * support;
        const int v_off = (iv0_ov % oversample) * support;
        const int w_off = MIN(MAX(iw0_ov, 0), w_oversample - 1) * w_support;

        // Grid visibility.
        const SUBGRID_TYPE local_vis = phasor * vis(i_row, c + start_ch);
        for (int iw = 0; iw < w_support; ++iw)
        {
            const double kern_w = w_kernel[w_off + iw];
            for (int iu = 0; iu < support; ++iu)
            {
                const double kern_wu = kern_w * uv_kernel[u_off + iu];
                const int ix_u = iu0 + iu;
                for (int iv = 0; iv < support; ++iv)
                {
                    const double kern_wuv = kern_wu * uv_kernel[v_off + iv];
                    const int ix_v = iv0 + iv;
                    const SUBGRID_TYPE grid_val (
                            (SG_VAL_TYPE) kern_wuv * local_vis
                    );
                    // The atomic adds will be very slow.
                    SG_VAL_TYPE* sg_real =
                            (SG_VAL_TYPE*)&subgrids(iw, ix_u, ix_v);
                    SG_VAL_TYPE* sg_imag = sg_real + 1;
                    sdp_atomic_add(sg_real, grid_val.real());
                    sdp_atomic_add(sg_imag, grid_val.imag());
                }
            }
        }
    }
}


// *INDENT-OFF*
SDP_CUDA_KERNEL(sdp_gridder_wtower_degrid<complex<double>, double, complex<double> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_degrid<complex<double>, double, complex<float> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_degrid<complex<float>, double, complex<float> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_degrid<complex<float>, float, complex<float> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_degrid<complex<double>, float, complex<double> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_degrid<complex<double>, float, complex<float> >)

SDP_CUDA_KERNEL(sdp_gridder_wtower_grid<complex<double>, double, complex<double> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_grid<complex<double>, double, complex<float> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_grid<complex<float>, double, complex<float> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_grid<complex<float>, float, complex<float> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_grid<complex<double>, float, complex<double> >)
SDP_CUDA_KERNEL(sdp_gridder_wtower_grid<complex<double>, float, complex<float> >)
// *INDENT-ON*
