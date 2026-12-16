/* See the LICENSE file at the top-level directory of this distribution. */

#include <cmath>
#include <complex>
#include <cstdlib>

#include "ska-sdp-func/fourier_transforms/sdp_fft.h"
#include "ska-sdp-func/grid_data/sdp_gridder_clamp_channels.h"
#include "ska-sdp-func/grid_data/sdp_gridder_grid_correct.h"
#include "ska-sdp-func/grid_data/sdp_gridder_utils.h"
#include "ska-sdp-func/grid_data/sdp_gridder_wtower_uvw.h"
#include "ska-sdp-func/math/sdp_math_macros.h"
#include "ska-sdp-func/sdp_func_global.h"
#include "ska-sdp-func/utility/sdp_mem_view.h"
#include "ska-sdp-func/utility/sdp_timer.h"

// Only do ska_sdp_phase per w-tower instead of per plane. On paper,
// this is strictly fewer memory accesses and floating point
// operations, but for some strange reasons it makes things *slower*.
// Hence, deactivated by default.
// #define PHASE_PER_WTOWER

using std::complex;

struct sdp_GridderWtowerUVW
{
    sdp_MemType type;
    sdp_GridProjection proj;
    int subgrid_size;
    int subgrid_pad;
    double w_step;
    int support;
    int oversampling;
    int w_support;
    int w_oversampling;
    int num_w_planes[2];
    sdp_Mem* uv_kernel;
    sdp_Mem* w_kernel;
    sdp_Mem* w_pattern;
    sdp_Fft* fft_fwd;
    sdp_Fft* fft_bwd;
    sdp_Mem* uv_kernel_gpu;
    sdp_Mem* w_kernel_gpu;
    sdp_Mem* w_pattern_gpu;
    sdp_Fft* fft_fwd_gpu;
    sdp_Fft* fft_bwd_gpu;
};

// Begin anonymous namespace for file-local functions.
namespace {

template<typename VIS_TYPE>
SDP_INLINE
static VIS_TYPE phase_rotate_phasor(
        const sdp_GridderWtowerUVW* plan,
        double uu,
        double vv,
        double ww
)
{
    typedef typename VIS_TYPE::value_type num_t;
    const double dot =
            uu * plan->proj.shift_l +
            vv * plan->proj.shift_m +
            ww * plan->proj.shift_n;
    // Use fmod to reduce range to ensure accuracy with single
    // precision visibilities
    const num_t phase = 2.0 * M_PI * static_cast<num_t>(fmod(dot, 1.0));
    return VIS_TYPE { std::cos(phase), std::sin(phase) };
}


// Local function to do the degridding.
template<typename SUBGRID_TYPE, typename UVW_TYPE, typename VIS_TYPE>
int64_t degrid(
        const sdp_GridderWtowerUVW* plan,
        const sdp_Mem* subgrids,
        int w_plane,
        int subgrid_offset_u,
        int subgrid_offset_v,
        int subgrid_offset_w,
        double freq0_hz,
        double dfreq_hz,
        int64_t start_row,
        int64_t end_row,
        const sdp_Mem* uvws,
        const sdp_MemViewCpu<const int, 1>& start_chs,
        const sdp_MemViewCpu<const int, 1>& end_chs,
        sdp_Mem* vis,
        sdp_Error* status
)
{
    if (*status) return 0;
    sdp_MemViewCpu<const SUBGRID_TYPE, 3> subgrids_;
    sdp_MemViewCpu<const UVW_TYPE, 2> uvws_;
    sdp_MemViewCpu<VIS_TYPE, 2> vis_;
    sdp_mem_check_and_view(subgrids, &subgrids_, status);
    sdp_mem_check_and_view(uvws, &uvws_, status);
    sdp_mem_check_and_view(vis, &vis_, status);
    const double* RESTRICT uv_kernel =
            (const double*) sdp_mem_data_const(plan->uv_kernel);
    const double* RESTRICT w_kernel =
            (const double*) sdp_mem_data_const(plan->w_kernel);
    const int half_subgrid = plan->subgrid_size / 2;
    const int oversample = plan->oversampling;
    const int w_oversample = plan->w_oversampling;
    const int support = plan->support;
    const int w_support = plan->w_support;
    const double theta_l = plan->proj.theta_l;
    const double theta_m = plan->proj.theta_m;
    const double w_step = plan->w_step;
    const double theta_l_ov = theta_l * oversample;
    const double theta_m_ov = theta_m * oversample;
    const double w_step_ov = 1.0 / w_step * w_oversample;
    const int half_sg_size_ov = (half_subgrid - support / 2 + 1) * oversample;
    int64_t num_degridded = 0;

    // Loop over rows. Each row contains visibilities for all channels.
    #pragma omp parallel for schedule(dynamic, 500)
    for (int64_t i_row = start_row; i_row < end_row; ++i_row)
    {
        // Skip if there's no visibility to degrid.
        int64_t start_ch = start_chs(i_row), end_ch = end_chs(i_row);
        if (start_ch >= end_ch) continue;

        // Select only visibilities on this w-plane.
        const UVW_TYPE uvw[] = {
            uvws_(i_row, 0), uvws_(i_row, 1), uvws_(i_row, 2)
        };
        const double min_w = (w_plane + subgrid_offset_w - 1) * w_step
                - w_step / 2 / w_oversample;
        const double max_w = (w_plane + subgrid_offset_w) * w_step
                - w_step / 2 / w_oversample;
        sdp_gridder_clamp_channels_inline(
                uvw[2], freq0_hz, dfreq_hz, &start_ch, &end_ch, min_w, max_w
        );

        // Check number of visibilities to degrid
        const int64_t chs = end_ch - start_ch;
        if (chs <= 0) continue;

        // Scale UVWs.
        const double s_uvw0 = (freq0_hz + start_ch * dfreq_hz) / C_0;
        const double s_duvw = dfreq_hz / C_0;
        double uvw0[] = {uvw[0] * s_uvw0, uvw[1] * s_uvw0, uvw[2] * s_uvw0};
        const double duvw[] = {
            uvw[0] * s_duvw, uvw[1] * s_duvw, uvw[2] * s_duvw
        };

        // Calculate phase rotation phasors
        const VIS_TYPE phasor0 = phase_rotate_phasor<VIS_TYPE>(
                plan, -uvw0[0], -uvw0[1], -uvw0[2]
        );
        const VIS_TYPE dphasor = phase_rotate_phasor<VIS_TYPE>(
                plan, -duvw[0], -duvw[1], -duvw[2]
        );

        // Apply offset (make relative to subgrid centre)
        uvw0[0] -= subgrid_offset_u / theta_l;
        uvw0[1] -= subgrid_offset_v / theta_m;
        uvw0[2] -= ((subgrid_offset_w + w_plane - 1) * w_step);

        // Bounds check.
        const double u_min = floor(theta_l * uvw0[0]);
        const double u_max = ceil(theta_l * (uvw0[0] + (chs - 1) * duvw[0]));
        const double v_min = floor(theta_m * uvw0[1]);
        const double v_max = ceil(theta_m * (uvw0[1] + (chs - 1) * duvw[1]));
        if (u_min - support / 2 < -half_subgrid ||
                u_max + support / 2 > half_subgrid ||
                v_min - support / 2 < -half_subgrid ||
                v_max + support / 2 > half_subgrid)
        {
            SDP_LOG_CRITICAL(
                    "Skipping visibilities! sg_off=(%d,%d) u in [%g,%g] v in [%g,%g] support=%d sg_size=%d",
                    subgrid_offset_u,
                    subgrid_offset_v,
                    u_min,
                    u_max,
                    v_min,
                    v_max,
                    support,
                    plan->subgrid_size
            );
            continue;
        }

        // Loop over selected channels.
        num_degridded += chs;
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
            // w-offset needs to be clamped, because due to floating point
            // inaccuracies the bounds check above can't actually guarantee
            // iw0_ov >= 0 and iw0_ov < w_oversample. The chance might be about
            // one in a trillion - which sounds remote. But with potentially
            // quadrillions of visibilities to degrid, this makes it almost
            // certain to happen multiple times in an observation! Fortunately,
            // this also means that this clamp only introduces a neglible
            // error in an extremely rare corner case.
            const int w_off = MIN(MAX(iw0_ov, 0), w_oversample - 1) * w_support;

            // Degrid visibility.
            SUBGRID_TYPE local_vis = (SUBGRID_TYPE) 0;
            for (int iw = 0; iw < w_support; ++iw)
            {
                SUBGRID_TYPE local_vis_u = (SUBGRID_TYPE) 0;
                #pragma GCC ivdep
                #pragma GCC unroll(8)
                for (int iu = 0; iu < support; ++iu)
                {
                    const int ix_u = iu0 + iu;
                    SUBGRID_TYPE local_vis_v = (SUBGRID_TYPE) 0;
                    #pragma GCC ivdep
                    #pragma GCC unroll(8)
                    for (int iv = 0; iv < support; ++iv)
                    {
                        const int ix_v = iv0 + iv;
                        local_vis_v += (
                            (SUBGRID_TYPE) uv_kernel[v_off + iv] *
                            subgrids_(iw, ix_u, ix_v)
                        );
                    }
                    local_vis_u += (
                        (SUBGRID_TYPE) uv_kernel[u_off + iu] *
                        local_vis_v
                    );
                }
                local_vis += (SUBGRID_TYPE) w_kernel[w_off + iw] * local_vis_u;
            }
            vis_(i_row, c + start_ch) += phasor * (VIS_TYPE) local_vis;
        }
    }

    return num_degridded;
}


// Local function to call the CPU degridding kernel.
int64_t degrid_cpu(
        const sdp_GridderWtowerUVW* plan,
        const sdp_Mem* subgrids,
        int w_plane,
        int subgrid_offset_u,
        int subgrid_offset_v,
        int subgrid_offset_w,
        double freq0_hz,
        double dfreq_hz,
        int64_t start_row,
        int64_t end_row,
        const sdp_Mem* uvws,
        const sdp_Mem* start_chs,
        const sdp_Mem* end_chs,
        sdp_Mem* vis,
        sdp_Error* status
)
{
    if (*status) return 0;
    sdp_MemViewCpu<const int, 1> start_chs_, end_chs_;
    sdp_mem_check_and_view(start_chs, &start_chs_, status);
    sdp_mem_check_and_view(end_chs, &end_chs_, status);
    if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_DOUBLE &&
            sdp_mem_type(uvws) == SDP_MEM_DOUBLE &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_DOUBLE)
    {
        return degrid<complex<double>, double, complex<double> >(plan, subgrids,
                w_plane, subgrid_offset_u, subgrid_offset_v, subgrid_offset_w,
                freq0_hz, dfreq_hz, start_row, end_row, uvws,
                start_chs_, end_chs_, vis, status
        );
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_DOUBLE &&
            sdp_mem_type(uvws) == SDP_MEM_FLOAT &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        return degrid<complex<double>, float, complex<float> >(plan, subgrids,
                w_plane, subgrid_offset_u, subgrid_offset_v, subgrid_offset_w,
                freq0_hz, dfreq_hz, start_row, end_row, uvws,
                start_chs_, end_chs_, vis, status
        );
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_FLOAT &&
            sdp_mem_type(uvws) == SDP_MEM_DOUBLE &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        return degrid<complex<float>, double, complex<float> >(plan, subgrids,
                w_plane, subgrid_offset_u, subgrid_offset_v, subgrid_offset_w,
                freq0_hz, dfreq_hz, start_row, end_row, uvws,
                start_chs_, end_chs_, vis, status
        );
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_FLOAT &&
            sdp_mem_type(uvws) == SDP_MEM_FLOAT &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        return degrid<complex<float>, float, complex<float> >(plan, subgrids,
                w_plane, subgrid_offset_u, subgrid_offset_v, subgrid_offset_w,
                freq0_hz, dfreq_hz, start_row, end_row, uvws,
                start_chs_, end_chs_, vis, status
        );
    }
    else
    {
        *status = SDP_ERR_DATA_TYPE;
        SDP_LOG_ERROR("Unsupported data types: "
                "subgrids has type %s; uvws has type %s; vis has type %s",
                sdp_mem_type_name(sdp_mem_type(subgrids)),
                sdp_mem_type_name(sdp_mem_type(uvws)),
                sdp_mem_type_name(sdp_mem_type(vis))
        );
        return 0;
    }
}


// Local function to call the GPU degridding kernel.
void degrid_gpu(
        const sdp_GridderWtowerUVW* plan,
        const sdp_Mem* subgrids,
        int w_plane,
        int subgrid_offset_u,
        int subgrid_offset_v,
        int subgrid_offset_w,
        double freq0_hz,
        double dfreq_hz,
        int64_t start_row,
        int64_t end_row,
        const sdp_Mem* uvws,
        const sdp_Mem* start_chs,
        const sdp_Mem* end_chs,
        sdp_Mem* vis,
        sdp_Error* status
)
{
    if (*status) return;
    uint64_t num_threads[] = {256, 1, 1}, num_blocks[] = {1, 1, 1};
    const char* kernel_name = 0;
    int is_dbl_sg = 0;
    int is_dbl_uvw = 0;
    int is_dbl_vis = 0;
    const int64_t num_rows = sdp_mem_shape_dim(vis, 0);
    sdp_MemViewGpu<const complex<double>, 3> subgrids_dbl;
    sdp_MemViewGpu<const complex<float>, 3> subgrids_flt;
    sdp_MemViewGpu<const double, 2> uvws_dbl;
    sdp_MemViewGpu<const float, 2> uvws_flt;
    sdp_MemViewGpu<complex<double>, 2> vis_dbl;
    sdp_MemViewGpu<complex<float>, 2> vis_flt;
    sdp_MemViewGpu<const int, 1> start_chs_, end_chs_;
    sdp_mem_check_and_view(start_chs, &start_chs_, status);
    sdp_mem_check_and_view(end_chs, &end_chs_, status);
    if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_DOUBLE &&
            sdp_mem_type(uvws) == SDP_MEM_DOUBLE &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_DOUBLE)
    {
        is_dbl_sg = 1;
        is_dbl_uvw = 1;
        is_dbl_vis = 1;
        sdp_mem_check_and_view(subgrids, &subgrids_dbl, status);
        sdp_mem_check_and_view(uvws, &uvws_dbl, status);
        sdp_mem_check_and_view(vis, &vis_dbl, status);
        kernel_name = "sdp_gridder_wtower_degrid"
                "<complex<double>, double, complex<double> >";
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_DOUBLE &&
            sdp_mem_type(uvws) == SDP_MEM_FLOAT &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        is_dbl_sg = 1;
        is_dbl_uvw = 0;
        is_dbl_vis = 0;
        sdp_mem_check_and_view(subgrids, &subgrids_dbl, status);
        sdp_mem_check_and_view(uvws, &uvws_flt, status);
        sdp_mem_check_and_view(vis, &vis_flt, status);
        kernel_name = "sdp_gridder_wtower_degrid"
                "<complex<double>, float, complex<float> >";
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_FLOAT &&
            sdp_mem_type(uvws) == SDP_MEM_DOUBLE &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        is_dbl_sg = 0;
        is_dbl_uvw = 1;
        is_dbl_vis = 0;
        sdp_mem_check_and_view(subgrids, &subgrids_flt, status);
        sdp_mem_check_and_view(uvws, &uvws_dbl, status);
        sdp_mem_check_and_view(vis, &vis_flt, status);
        kernel_name = "sdp_gridder_wtower_degrid"
                "<complex<float>, double, complex<float> >";
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_FLOAT &&
            sdp_mem_type(uvws) == SDP_MEM_FLOAT &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        is_dbl_sg = 0;
        is_dbl_uvw = 0;
        is_dbl_vis = 0;
        sdp_mem_check_and_view(subgrids, &subgrids_flt, status);
        sdp_mem_check_and_view(uvws, &uvws_flt, status);
        sdp_mem_check_and_view(vis, &vis_flt, status);
        kernel_name = "sdp_gridder_wtower_degrid"
                "<complex<float>, float, complex<float> >";
    }
    else
    {
        *status = SDP_ERR_DATA_TYPE;
        SDP_LOG_ERROR("Unsupported data types: "
                "subgrids has type %s; uvws has type %s; vis has type %s",
                sdp_mem_type_name(sdp_mem_type(subgrids)),
                sdp_mem_type_name(sdp_mem_type(uvws)),
                sdp_mem_type_name(sdp_mem_type(vis))
        );
        return;
    }
    const void* arg[] = {
        is_dbl_sg ? (const void*) &subgrids_dbl : (const void*) &subgrids_flt,
        &w_plane,
        &subgrid_offset_u,
        &subgrid_offset_v,
        &subgrid_offset_w,
        (const void*) &freq0_hz,
        (const void*) &dfreq_hz,
        (const void*) &start_row,
        (const void*) &end_row,
        is_dbl_uvw ? (const void*) &uvws_dbl : (const void*) &uvws_flt,
        (const void*) &start_chs_,
        (const void*) &end_chs_,
        sdp_mem_gpu_buffer_const(plan->uv_kernel_gpu, status),
        sdp_mem_gpu_buffer_const(plan->w_kernel_gpu, status),
        &plan->subgrid_size,
        &plan->support,
        &plan->w_support,
        &plan->oversampling,
        &plan->w_oversampling,
        (const void*) &plan->proj.theta_l,
        (const void*) &plan->proj.theta_m,
        (const void*) &plan->w_step,
        (const void*) &plan->proj.shift_l,
        (const void*) &plan->proj.shift_m,
        (const void*) &plan->proj.shift_n,
        is_dbl_vis ? (const void*) &vis_dbl : (const void*) &vis_flt
    };
    num_blocks[0] = (num_rows + num_threads[0] - 1) / num_threads[0];
    sdp_launch_cuda_kernel(kernel_name,
            num_blocks, num_threads, 0, 0, arg, status
    );
}


// Local function to do the gridding.
template<typename SUBGRID_TYPE, typename UVW_TYPE, typename VIS_TYPE>
int64_t grid(
        const sdp_GridderWtowerUVW* plan,
        sdp_Mem* subgrids,
        int w_plane,
        int subgrid_offset_u,
        int subgrid_offset_v,
        int subgrid_offset_w,
        double freq0_hz,
        double dfreq_hz,
        int64_t start_row,
        int64_t end_row,
        const sdp_Mem* uvws,
        const sdp_MemViewCpu<const int, 1>& start_chs,
        const sdp_MemViewCpu<const int, 1>& end_chs,
        const sdp_Mem* vis,
        sdp_Error* status
)
{
    if (*status) return 0;
    sdp_MemViewCpu<SUBGRID_TYPE, 3> subgrids_;
    sdp_MemViewCpu<const UVW_TYPE, 2> uvws_;
    sdp_MemViewCpu<const VIS_TYPE, 2> vis_;
    sdp_mem_check_and_view(subgrids, &subgrids_, status);
    sdp_mem_check_and_view(uvws, &uvws_, status);
    sdp_mem_check_and_view(vis, &vis_, status);
    const double* RESTRICT uv_kernel =
            (const double*) sdp_mem_data_const(plan->uv_kernel);
    const double* RESTRICT w_kernel =
            (const double*) sdp_mem_data_const(plan->w_kernel);
    const int half_subgrid = plan->subgrid_size / 2;
    const int oversample = plan->oversampling;
    const int w_oversample = plan->w_oversampling;
    const int support = plan->support;
    const int w_support = plan->w_support;
    const double theta_l = plan->proj.theta_l;
    const double theta_m = plan->proj.theta_m;
    const double w_step = plan->w_step;
    const double theta_l_ov = theta_l * oversample;
    const double theta_m_ov = theta_m * oversample;
    const double w_step_ov = 1.0 / w_step * w_oversample;
    const int half_sg_size_ov = (half_subgrid - support / 2 + 1) * oversample;
    int64_t num_gridded = 0;

    // Loop over rows. Each row contains visibilities for all channels.
    for (int64_t i_row = start_row; i_row < end_row; ++i_row)
    {
        // Skip if there's no visibility to grid.
        int64_t start_ch = start_chs(i_row), end_ch = end_chs(i_row);
        if (start_ch >= end_ch) continue;

        // Select only visibilities on this w-plane.
        const UVW_TYPE uvw[] = {
            uvws_(i_row, 0), uvws_(i_row, 1), uvws_(i_row, 2)
        };
        const double min_w = (w_plane + subgrid_offset_w - 1) * w_step
                - w_step / 2 / w_oversample;
        const double max_w = (w_plane + subgrid_offset_w) * w_step
                - w_step / 2 / w_oversample;
        sdp_gridder_clamp_channels_inline(
                uvw[2], freq0_hz, dfreq_hz, &start_ch, &end_ch, min_w, max_w
        );

        // Check number of visibilities to grid
        const int64_t chs = end_ch - start_ch;
        if (chs <= 0) continue;

        // Scale UVWs.
        const double s_uvw0 = (freq0_hz + start_ch * dfreq_hz) / C_0;
        const double s_duvw = dfreq_hz / C_0;
        double uvw0[] = {uvw[0] * s_uvw0, uvw[1] * s_uvw0, uvw[2] * s_uvw0};
        const double duvw[] = {
            uvw[0] * s_duvw, uvw[1] * s_duvw, uvw[2] * s_duvw
        };

        // Calculate phase rotation phasors
        const VIS_TYPE phasor0 = phase_rotate_phasor<VIS_TYPE>(
                plan, uvw0[0], uvw0[1], uvw0[2]
        );
        const VIS_TYPE dphasor = phase_rotate_phasor<VIS_TYPE>(
                plan, duvw[0], duvw[1], duvw[2]
        );

        // Apply offset (make relative to subgrid centre)
        uvw0[0] -= subgrid_offset_u / theta_l;
        uvw0[1] -= subgrid_offset_v / theta_m;
        uvw0[2] -= ((subgrid_offset_w + w_plane - 1) * w_step);

        // Bounds check.
        const double u_min = floor(theta_l * uvw0[0]);
        const double u_max = ceil(theta_l * (uvw0[0] + (chs - 1) * duvw[0]));
        const double v_min = floor(theta_m * uvw0[1]);
        const double v_max = ceil(theta_m * (uvw0[1] + (chs - 1) * duvw[1]));
        if (u_min - support / 2 < -half_subgrid ||
                u_max + support / 2 > half_subgrid ||
                v_min - support / 2 < -half_subgrid ||
                v_max + support / 2 > half_subgrid)
        {
            SDP_LOG_CRITICAL(
                    "Skipping visibilities! sg_off=(%d,%d) u in [%g,%g] v in [%g,%g] support=%d sg_size=%d",
                    subgrid_offset_u,
                    subgrid_offset_v,
                    u_min,
                    u_max,
                    v_min,
                    v_max,
                    support,
                    plan->subgrid_size
            );
            continue;
        }

        // Loop over selected channels.
        num_gridded += chs;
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
            const SUBGRID_TYPE local_vis =
                    (SUBGRID_TYPE) (phasor * vis_(i_row, c + start_ch));
            for (int iw = 0; iw < w_support; ++iw)
            {
                const SUBGRID_TYPE local_vis_w = (
                    (SUBGRID_TYPE) w_kernel[w_off + iw] * local_vis
                );
                #pragma GCC ivdep
                #pragma GCC unroll(8)
                for (int iu = 0; iu < support; ++iu)
                {
                    const SUBGRID_TYPE local_vis_u = (
                        (SUBGRID_TYPE) uv_kernel[u_off + iu] * local_vis_w
                    );
                    const int ix_u = iu0 + iu;
                    #pragma GCC ivdep
                    #pragma GCC unroll(8)
                    for (int iv = 0; iv < support; ++iv)
                    {
                        const int ix_v = iv0 + iv;
                        subgrids_(iw, ix_u, ix_v) += (
                            (SUBGRID_TYPE) uv_kernel[v_off + iv] * local_vis_u
                        );
                    }
                }
            }
        }
    }

    return num_gridded;
}


// Local function to call the CPU gridding kernel.
int64_t grid_cpu(
        const sdp_GridderWtowerUVW* plan,
        sdp_Mem* subgrids,
        int w_plane,
        int subgrid_offset_u,
        int subgrid_offset_v,
        int subgrid_offset_w,
        double freq0_hz,
        double dfreq_hz,
        int64_t start_row,
        int64_t end_row,
        const sdp_Mem* uvws,
        const sdp_Mem* start_chs,
        const sdp_Mem* end_chs,
        const sdp_Mem* vis,
        sdp_Error* status
)
{
    if (*status) return 0;
    sdp_MemViewCpu<const int, 1> start_chs_, end_chs_;
    sdp_mem_check_and_view(start_chs, &start_chs_, status);
    sdp_mem_check_and_view(end_chs, &end_chs_, status);
    if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_DOUBLE &&
            sdp_mem_type(uvws) == SDP_MEM_DOUBLE &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_DOUBLE)
    {
        return grid<complex<double>, double, complex<double> >(plan, subgrids,
                w_plane, subgrid_offset_u, subgrid_offset_v, subgrid_offset_w,
                freq0_hz, dfreq_hz, start_row, end_row, uvws,
                start_chs_, end_chs_, vis, status
        );
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_DOUBLE &&
            sdp_mem_type(uvws) == SDP_MEM_FLOAT &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        return grid<complex<double>, float, complex<float> >(plan, subgrids,
                w_plane, subgrid_offset_u, subgrid_offset_v, subgrid_offset_w,
                freq0_hz, dfreq_hz, start_row, end_row, uvws,
                start_chs_, end_chs_, vis, status
        );
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_FLOAT &&
            sdp_mem_type(uvws) == SDP_MEM_DOUBLE &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        return grid<complex<float>, double, complex<float> >(plan, subgrids,
                w_plane, subgrid_offset_u, subgrid_offset_v, subgrid_offset_w,
                freq0_hz, dfreq_hz, start_row, end_row, uvws,
                start_chs_, end_chs_, vis, status
        );
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_FLOAT &&
            sdp_mem_type(uvws) == SDP_MEM_FLOAT &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        return grid<complex<float>, float, complex<float> >(plan, subgrids,
                w_plane, subgrid_offset_u, subgrid_offset_v, subgrid_offset_w,
                freq0_hz, dfreq_hz, start_row, end_row, uvws,
                start_chs_, end_chs_, vis, status
        );
    }
    else
    {
        *status = SDP_ERR_DATA_TYPE;
        SDP_LOG_ERROR("Unsupported data types: "
                "subgrids has type %s; uvws has type %s; vis has type %s",
                sdp_mem_type_name(sdp_mem_type(subgrids)),
                sdp_mem_type_name(sdp_mem_type(uvws)),
                sdp_mem_type_name(sdp_mem_type(vis))
        );
        return 0;
    }
}


// Local function to call the GPU gridding kernel.
void grid_gpu(
        const sdp_GridderWtowerUVW* plan,
        sdp_Mem* subgrids,
        int w_plane,
        int subgrid_offset_u,
        int subgrid_offset_v,
        int subgrid_offset_w,
        double freq0_hz,
        double dfreq_hz,
        int64_t start_row,
        int64_t end_row,
        const sdp_Mem* uvws,
        const sdp_Mem* start_chs,
        const sdp_Mem* end_chs,
        const sdp_Mem* vis,
        sdp_Error* status
)
{
    if (*status) return;
    uint64_t num_threads[] = {256, 1, 1}, num_blocks[] = {1, 1, 1};
    const char* kernel_name = 0;
    int is_dbl_sg = 0;
    int is_dbl_uvw = 0;
    int is_dbl_vis = 0;
    const int64_t num_rows = sdp_mem_shape_dim(vis, 0);
    sdp_MemViewGpu<complex<double>, 3> subgrids_dbl;
    sdp_MemViewGpu<complex<float>, 3> subgrids_flt;
    sdp_MemViewGpu<const double, 2> uvws_dbl;
    sdp_MemViewGpu<const float, 2> uvws_flt;
    sdp_MemViewGpu<const complex<double>, 2> vis_dbl;
    sdp_MemViewGpu<const complex<float>, 2> vis_flt;
    sdp_MemViewGpu<const int, 1> start_chs_, end_chs_;
    sdp_mem_check_and_view(start_chs, &start_chs_, status);
    sdp_mem_check_and_view(end_chs, &end_chs_, status);
    if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_DOUBLE &&
            sdp_mem_type(uvws) == SDP_MEM_DOUBLE &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_DOUBLE)
    {
        is_dbl_sg = 1;
        is_dbl_uvw = 1;
        is_dbl_vis = 1;
        sdp_mem_check_and_view(subgrids, &subgrids_dbl, status);
        sdp_mem_check_and_view(uvws, &uvws_dbl, status);
        sdp_mem_check_and_view(vis, &vis_dbl, status);
        kernel_name = "sdp_gridder_wtower_grid"
                "<complex<double>, double, complex<double> >";
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_DOUBLE &&
            sdp_mem_type(uvws) == SDP_MEM_FLOAT &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        is_dbl_sg = 1;
        is_dbl_uvw = 0;
        is_dbl_vis = 0;
        sdp_mem_check_and_view(subgrids, &subgrids_dbl, status);
        sdp_mem_check_and_view(uvws, &uvws_flt, status);
        sdp_mem_check_and_view(vis, &vis_flt, status);
        kernel_name = "sdp_gridder_wtower_grid"
                "<complex<double>, float, complex<float> >";
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_FLOAT &&
            sdp_mem_type(uvws) == SDP_MEM_DOUBLE &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        is_dbl_sg = 0;
        is_dbl_uvw = 1;
        is_dbl_vis = 0;
        sdp_mem_check_and_view(subgrids, &subgrids_flt, status);
        sdp_mem_check_and_view(uvws, &uvws_dbl, status);
        sdp_mem_check_and_view(vis, &vis_flt, status);
        kernel_name = "sdp_gridder_wtower_grid"
                "<complex<float>, double, complex<float> >";
    }
    else if (sdp_mem_type(subgrids) == SDP_MEM_COMPLEX_FLOAT &&
            sdp_mem_type(uvws) == SDP_MEM_FLOAT &&
            sdp_mem_type(vis) == SDP_MEM_COMPLEX_FLOAT)
    {
        is_dbl_sg = 0;
        is_dbl_uvw = 0;
        is_dbl_vis = 0;
        sdp_mem_check_and_view(subgrids, &subgrids_flt, status);
        sdp_mem_check_and_view(uvws, &uvws_flt, status);
        sdp_mem_check_and_view(vis, &vis_flt, status);
        kernel_name = "sdp_gridder_wtower_grid"
                "<complex<float>, float, complex<float> >";
    }
    else
    {
        *status = SDP_ERR_DATA_TYPE;
        SDP_LOG_ERROR("Unsupported data types: "
                "subgrids has type %s; uvws has type %s; vis has type %s",
                sdp_mem_type_name(sdp_mem_type(subgrids)),
                sdp_mem_type_name(sdp_mem_type(uvws)),
                sdp_mem_type_name(sdp_mem_type(vis))
        );
    }
    const void* arg[] = {
        is_dbl_sg ? (const void*) &subgrids_dbl : (const void*) &subgrids_flt,
        &w_plane,
        &subgrid_offset_u,
        &subgrid_offset_v,
        &subgrid_offset_w,
        (const void*) &freq0_hz,
        (const void*) &dfreq_hz,
        (const void*) &start_row,
        (const void*) &end_row,
        is_dbl_uvw ? (const void*) &uvws_dbl : (const void*) &uvws_flt,
        (const void*) &start_chs_,
        (const void*) &end_chs_,
        sdp_mem_gpu_buffer_const(plan->uv_kernel_gpu, status),
        sdp_mem_gpu_buffer_const(plan->w_kernel_gpu, status),
        &plan->subgrid_size,
        &plan->support,
        &plan->w_support,
        &plan->oversampling,
        &plan->w_oversampling,
        (const void*) &plan->proj.theta_l,
        (const void*) &plan->proj.theta_m,
        (const void*) &plan->w_step,
        (const void*) &plan->proj.shift_l,
        (const void*) &plan->proj.shift_m,
        (const void*) &plan->proj.shift_n,
        is_dbl_vis ? (const void*) &vis_dbl : (const void*) &vis_flt
    };
    num_blocks[0] = (num_rows + num_threads[0] - 1) / num_threads[0];
    sdp_launch_cuda_kernel(kernel_name,
            num_blocks, num_threads, 0, 0, arg, status
    );
}

} // End anonymous namespace for file-local functions.


sdp_GridderWtowerUVW* sdp_gridder_wtower_uvw_create(
        sdp_MemType type,
        sdp_GridProjection proj,
        int subgrid_size,
        double w_step,
        int support,
        int oversampling,
        int w_support,
        int w_oversampling,
        sdp_Error* status
)
{
    if (subgrid_size % 2 != 0)
    {
        // If subgrid_size isn't even, the current FFT shift won't be correct.
        *status = SDP_ERR_INVALID_ARGUMENT;
        SDP_LOG_ERROR(
                "Subgrid size must be even (value given was %d).", subgrid_size
        );
    }
    if (type != SDP_MEM_COMPLEX_FLOAT && type != SDP_MEM_COMPLEX_DOUBLE)
    {
        *status = SDP_ERR_INVALID_ARGUMENT;
        SDP_LOG_ERROR(
                "Gridder type must be SDP_MEM_COMPLEX_FLOAT or SDP_MEM_COMPLEX_DOUBLE"
        );
    }
    if (*status) return NULL;

    // Allocate
    sdp_GridderWtowerUVW* plan = (sdp_GridderWtowerUVW*) calloc(
            1, sizeof(sdp_GridderWtowerUVW)
    );
    plan->type = type;
    plan->proj = proj;
    plan->subgrid_size = subgrid_size;
    plan->subgrid_pad = 0;
    plan->w_step = w_step;
    plan->support = support;
    plan->oversampling = oversampling;
    plan->w_support = w_support;
    plan->w_oversampling = w_oversampling;

    // Generate oversampled convolution kernel (uv_kernel).
    const int64_t uv_conv_shape[] = {plan->oversampling + 1, plan->support};
    plan->uv_kernel = sdp_mem_create(
            SDP_MEM_DOUBLE, SDP_MEM_CPU, 2, uv_conv_shape, status
    );
    sdp_gridder_make_pswf_kernel(plan->support, plan->uv_kernel, status);

    // Generate oversampled w convolution kernel (w_kernel).
    const int64_t w_conv_shape[] = {plan->w_oversampling + 1, plan->w_support};
    plan->w_kernel = sdp_mem_create(
            SDP_MEM_DOUBLE, SDP_MEM_CPU, 2, w_conv_shape, status
    );
    sdp_gridder_make_pswf_kernel(plan->w_support, plan->w_kernel, status);

    // Create FFT plans
    const int64_t subgrid_shape[] = {subgrid_size, subgrid_size};
    const int64_t subgrid_pad[] = {0, plan->subgrid_pad};
    sdp_Mem* subgrid = sdp_mem_create_padded(
            type,
            SDP_MEM_CPU,
            2,
            subgrid_shape,
            subgrid_pad,
            status
    );
    // TODO: Theoretically it is pretty pointless to have to have two
    // plans for backwards and forwards - only difference should be
    // the normalisation applied.
    plan->fft_fwd = sdp_fft_create(subgrid, subgrid, 2, true, status);
    plan->fft_bwd = sdp_fft_create(subgrid, subgrid, 2, false, status);
    sdp_mem_free(subgrid);

#ifdef SDP_HAVE_CUDA
    sdp_Mem* subgrid_gpu = sdp_mem_create_padded(
            type,
            SDP_MEM_GPU,
            2,
            subgrid_shape,
            subgrid_pad,
            status
    );
    plan->fft_fwd_gpu =
            sdp_fft_create(subgrid_gpu, subgrid_gpu, 2, true, status);
    plan->fft_bwd_gpu =
            sdp_fft_create(subgrid_gpu, subgrid_gpu, 2, false, status);
    sdp_mem_free(subgrid_gpu);
#endif

    // Generate w_pattern.
    // This is the iDFT of a sole visibility at (0, 0, w) - our plan is roughly
    // to convolve in uvw space by a delta function to move the grid in w.
    plan->w_pattern = sdp_mem_create(
            type, SDP_MEM_CPU, 2, subgrid_shape, status
    );
    sdp_GridProjection sg_proj = proj;
    sg_proj.size_l = subgrid_size;
    sg_proj.size_m = subgrid_size;
    sdp_gridder_make_w_pattern(sg_proj, w_step, plan->w_pattern, status);

    return plan;
}


int64_t sdp_gridder_wtower_uvw_degrid(
        sdp_GridderWtowerUVW* plan,
        const sdp_Mem* subgrid_image,
        int subgrid_offset_u,
        int subgrid_offset_v,
        int subgrid_offset_w,
        double freq0_hz,
        double dfreq_hz,
        const sdp_Mem* uvws,
        const sdp_Mem* start_chs,
        const sdp_Mem* end_chs,
        sdp_Mem* vis,
        int64_t start_row,
        int64_t end_row,
        sdp_Error* status
)
{
    if (*status) return 0;
    if (dfreq_hz == 0.0) dfreq_hz = 10; // Prevent possible divide-by-zero.
    const sdp_MemLocation loc = sdp_mem_location(vis);
    if (sdp_mem_location(subgrid_image) != loc ||
            sdp_mem_location(uvws) != loc ||
            sdp_mem_location(start_chs) != loc ||
            sdp_mem_location(end_chs) != loc)
    {
        *status = SDP_ERR_MEM_LOCATION;
        SDP_LOG_ERROR("All arrays must be in the same memory space");
        return 0;
    }
    if (start_row < 0 || end_row < 0)
    {
        start_row = 0;
        end_row = sdp_mem_shape_dim(uvws, 0);
    }

    // Copy internal arrays to GPU memory as required.
    sdp_Mem* w_pattern_ptr = plan->w_pattern;
    if (loc == SDP_MEM_GPU)
    {
        if (!plan->w_pattern_gpu)
        {
            plan->w_kernel_gpu = sdp_mem_create_copy(
                    plan->w_kernel, loc, status
            );
            plan->uv_kernel_gpu = sdp_mem_create_copy(
                    plan->uv_kernel, loc, status
            );
            plan->w_pattern_gpu = sdp_mem_create_copy(
                    plan->w_pattern, loc, status
            );
        }
        w_pattern_ptr = plan->w_pattern_gpu;
    }

    // Determine w-range.
    double c_min[] = {0, 0, 0}, c_max[] = {0, 0, 0};
    sdp_gridder_uvw_bounds_all(
            uvws, freq0_hz, dfreq_hz, start_chs, end_chs, c_min, c_max, status
    );

    // Get subgrid at first w-plane.
    const double eta = 1e-5;
    const int first_w_plane =
            (int) floor(
            c_min[2] / plan->w_step + 0.5 / plan->w_oversampling - eta
            ) - subgrid_offset_w + 1;
    const int last_w_plane =
            (int) floor(
            c_max[2] / plan->w_step + 0.5 / plan->w_oversampling + eta
            ) - subgrid_offset_w + 1;

    // First w-plane we need to generate is (support / 2) below the first one
    // with visibilities.
    const int64_t subgrid_shape[] = {plan->subgrid_size, plan->subgrid_size};
    const int64_t subgrid_pad[] = {0, plan->subgrid_pad};
    sdp_Mem* w_subgrid_image = sdp_mem_create_padded(
            plan->type, loc, 2, subgrid_shape, subgrid_pad, status
    );

    // Perform w_subgrid_image = subgrid_image /
    //             plan->w_pattern ** (first_w_plane - plan->w_support // 2)
    const int exponent = first_w_plane - plan->w_support / 2;
    sdp_gridder_scale_inv_array(
            w_subgrid_image,
            subgrid_image,
            w_pattern_ptr,
            exponent,
            true,
            status
    );

    // Pre-phase the array so we don't need to do it for every subgrid
    // individually
#ifdef PHASE_PER_WTOWER
    sdp_fft_phase(w_subgrid_image, status);
#endif

    // Create sub-grid stack, with size (w_support, subgrid_size, subgrid_size).
    const int64_t num_elements_sg = plan->subgrid_size *
            (plan->subgrid_size + plan->subgrid_pad);
    const int64_t subgrids_shape[] = {
        plan->w_support, plan->subgrid_size, plan->subgrid_size
    };
    const int64_t subgrids_pad[] = { 0, 0, plan->subgrid_pad };
    sdp_Mem* subgrids = sdp_mem_create_padded(
            plan->type, loc, 3, subgrids_shape, subgrids_pad, status
    );

    // Get a pointer to the last subgrid in the stack.
    const int64_t slice_offsets[] = {plan->w_support - 1, 0, 0};
    sdp_Mem* last_subgrid_ptr = sdp_mem_create_wrapper_for_slice(
            subgrids, slice_offsets, 2, subgrid_shape, status
    );

    // Fill sub-grid stack.
    for (int i = 0; i < plan->w_support; ++i)
    {
        // Perform subgrids[i] = fft(w_subgrid_image)
        // Copy w_subgrid_image to current sub-grid, and then do FFT in-place.
        const int64_t slice_offsets[] = {i, 0, 0};
        sdp_Mem* current_subgrid_ptr = sdp_mem_create_wrapper_for_slice(
                subgrids, slice_offsets, 2, subgrid_shape, status
        );
        sdp_mem_copy_contents(
                current_subgrid_ptr, w_subgrid_image,
                0, 0, num_elements_sg, status
        );
#ifndef PHASE_PER_WTOWER
        sdp_fft_phase(current_subgrid_ptr, status);
#endif
        sdp_fft_exec(loc == SDP_MEM_GPU ? plan->fft_fwd_gpu : plan->fft_fwd,
                current_subgrid_ptr, current_subgrid_ptr, status
        );
        sdp_fft_phase(current_subgrid_ptr, status);
        sdp_mem_free(current_subgrid_ptr);

        // Perform w_subgrid_image /= plan->w_pattern
        sdp_gridder_scale_inv_array(
                w_subgrid_image, w_subgrid_image, w_pattern_ptr, 1, true, status
        );
    }

    // Loop over w-planes.
    int64_t num_degridded = 0;
    const int num_w_planes = 1 + last_w_plane - first_w_plane;
    for (int w_plane = first_w_plane; w_plane <= last_w_plane; ++w_plane)
    {
        if (*status) break;

        // Move to next w-plane.
        if (w_plane != first_w_plane)
        {
            // Shift subgrids, add new w-plane.
            // subgrids[:-1] = subgrids[1:]
            sdp_gridder_shift_subgrids(subgrids, status);

            // subgrids[-1] = fft(w_subgrid_image)
            // Copy w_subgrid_image to last subgrid, and then do FFT in-place.
            sdp_mem_copy_contents(
                    last_subgrid_ptr, w_subgrid_image,
                    0, 0, num_elements_sg, status
            );
            sdp_mem_copy_contents(
                    last_subgrid_ptr, w_subgrid_image,
                    0, 0, num_elements_sg, status
            );
#ifndef PHASE_PER_WTOWER
            sdp_fft_phase(last_subgrid_ptr, status);
#endif
            sdp_fft_exec(loc == SDP_MEM_GPU ? plan->fft_fwd_gpu : plan->fft_fwd,
                    last_subgrid_ptr,
                    last_subgrid_ptr,
                    status
            );
            sdp_fft_phase(last_subgrid_ptr, status);

            // w_subgrid_image /= plan->w_pattern
            sdp_gridder_scale_inv_array(
                    w_subgrid_image,
                    w_subgrid_image,
                    w_pattern_ptr,
                    1,
                    true,
                    status
            );
        }

        if (loc == SDP_MEM_CPU)
        {
            num_degridded += degrid_cpu(
                    plan, subgrids, w_plane, subgrid_offset_u,
                    subgrid_offset_v, subgrid_offset_w, freq0_hz, dfreq_hz,
                    start_row, end_row, uvws, start_chs, end_chs, vis, status
            );
        }
        else if (loc == SDP_MEM_GPU)
        {
            degrid_gpu(
                    plan, subgrids, w_plane, subgrid_offset_u,
                    subgrid_offset_v, subgrid_offset_w, freq0_hz, dfreq_hz,
                    start_row, end_row, uvws, start_chs, end_chs, vis, status
            );
        }
    }

    // Update w-plane counter.
    #pragma omp atomic
    plan->num_w_planes[0] += num_w_planes;

    sdp_mem_free(w_subgrid_image);
    sdp_mem_free(subgrids);
    sdp_mem_free(last_subgrid_ptr);

    return num_degridded;
}


void sdp_gridder_wtower_uvw_degrid_correct(
        sdp_GridderWtowerUVW* plan,
        sdp_Mem* facet,
        int facet_offset_l,
        int facet_offset_m,
        int w_offset,
        sdp_Error* status
)
{
    sdp_gridder_grid_correct_pswf(plan->proj,
            plan->w_step,
            plan->support,
            plan->w_support,
            facet,
            facet_offset_l,
            facet_offset_m,
            status
    );
    if (sdp_mem_is_complex(facet))
    {
        sdp_gridder_grid_correct_w_stack(plan->proj,
                plan->w_step,
                facet,
                facet_offset_l,
                facet_offset_m,
                w_offset,
                false,
                status
        );
    }
}


int64_t sdp_gridder_wtower_uvw_grid(
        sdp_GridderWtowerUVW* plan,
        const sdp_Mem* vis,
        const sdp_Mem* uvws,
        const sdp_Mem* start_chs,
        const sdp_Mem* end_chs,
        double freq0_hz,
        double dfreq_hz,
        sdp_Mem* subgrid_image,
        int subgrid_offset_u,
        int subgrid_offset_v,
        int subgrid_offset_w,
        int64_t start_row,
        int64_t end_row,
        sdp_Error* status
)
{
    if (*status) return 0;
    if (dfreq_hz == 0.0) dfreq_hz = 10; // Prevent possible divide-by-zero.
    const sdp_MemLocation loc = sdp_mem_location(vis);
    if (sdp_mem_location(subgrid_image) != loc ||
            sdp_mem_location(uvws) != loc ||
            sdp_mem_location(start_chs) != loc ||
            sdp_mem_location(end_chs) != loc)
    {
        *status = SDP_ERR_MEM_LOCATION;
        SDP_LOG_ERROR("All arrays must be in the same memory space");
        return 0;
    }
    if (start_row < 0 || end_row < 0)
    {
        start_row = 0;
        end_row = sdp_mem_shape_dim(uvws, 0);
    }

    // Copy internal arrays to GPU memory as required.
    sdp_Mem* w_pattern_ptr = plan->w_pattern;
    if (loc == SDP_MEM_GPU)
    {
        if (!plan->w_pattern_gpu)
        {
            plan->w_kernel_gpu = sdp_mem_create_copy(
                    plan->w_kernel, loc, status
            );
            plan->uv_kernel_gpu = sdp_mem_create_copy(
                    plan->uv_kernel, loc, status
            );
            plan->w_pattern_gpu = sdp_mem_create_copy(
                    plan->w_pattern, loc, status
            );
        }
        w_pattern_ptr = plan->w_pattern_gpu;
    }

    // Determine w-range.
    double c_min[] = {0, 0, 0}, c_max[] = {0, 0, 0};
    sdp_gridder_uvw_bounds_all(
            uvws, freq0_hz, dfreq_hz, start_chs, end_chs, c_min, c_max, status
    );

    // Get subgrid at first w-plane.
    const double eta = 1e-5;
    const int first_w_plane =
            (int) floor(
            c_min[2] / plan->w_step + 0.5 / plan->w_oversampling - eta
            ) - subgrid_offset_w + 1;
    const int last_w_plane =
            (int) floor(
            c_max[2] / plan->w_step + 0.5 / plan->w_oversampling + eta
            ) - subgrid_offset_w + 1;

    // Create subgrid image and subgrids to accumulate on.
    const int64_t num_elements_sg = plan->subgrid_size *
            (plan->subgrid_size + plan->subgrid_pad);
    const int64_t subgrid_shape[] = {plan->subgrid_size, plan->subgrid_size};
    const int64_t subgrids_shape[] = {
        plan->w_support, plan->subgrid_size, plan->subgrid_size
    };
    const int64_t subgrids_pad[] = {0, 0, plan->subgrid_pad};
    const int64_t subgrid_pad[] = {0, plan->subgrid_pad};
    sdp_Mem* subgrids = sdp_mem_create_padded(
            plan->type,
            loc,
            3,
            subgrids_shape,
            subgrids_pad,
            status
    );
    sdp_mem_set_value(subgrids, 0, status);
    sdp_Mem* w_subgrid_image = sdp_mem_create_padded(
            SDP_MEM_COMPLEX_DOUBLE, loc, 2, subgrid_shape, subgrid_pad, status
    );
    sdp_mem_set_value(w_subgrid_image, 0, status);

    // Create the scratch buffer.
    sdp_Mem* fft_buffer = sdp_mem_create_padded(
            plan->type, loc, 2, subgrid_shape, subgrid_pad, status
    );

    // Loop over w-planes.
    const int num_w_planes = 1 + last_w_plane - first_w_plane;
    int64_t num_gridded = 0;
    for (int w_plane = first_w_plane; w_plane <= last_w_plane; ++w_plane)
    {
        if (*status) break;

        // Move to next w-plane.
        if (w_plane != first_w_plane)
        {
            // Accumulate zero-th subgrid, shift, clear upper subgrid.
            // w_subgrid_image /= plan->w_pattern
            sdp_gridder_scale_inv_array(
                    w_subgrid_image,
                    w_subgrid_image,
                    w_pattern_ptr,
                    1,
                    true,
                    status
            );

            // w_subgrid_image += ifft(subgrids[0])
            sdp_mem_copy_contents(
                    fft_buffer, subgrids, 0, 0, num_elements_sg, status
            );
            sdp_fft_phase(fft_buffer, status);
            sdp_fft_exec(loc == SDP_MEM_GPU ? plan->fft_bwd_gpu : plan->fft_bwd,
                    fft_buffer, fft_buffer, status
            );
#ifndef PHASE_PER_WTOWER
            sdp_fft_phase(fft_buffer, status);
#endif
            sdp_gridder_accumulate_scaled_arrays(
                    w_subgrid_image, fft_buffer, 0, 0, false, status
            );

            // subgrids[:-1] = subgrids[1:]
            sdp_gridder_shift_subgrids(subgrids, status);

            // subgrids[-1] = 0
            sdp_mem_clear_portion(
                    subgrids,
                    num_elements_sg * (plan->w_support - 1),
                    num_elements_sg,
                    status
            );
        }

        if (loc == SDP_MEM_CPU)
        {
            num_gridded += grid_cpu(plan, subgrids, w_plane, subgrid_offset_u,
                    subgrid_offset_v, subgrid_offset_w, freq0_hz, dfreq_hz,
                    start_row, end_row, uvws, start_chs, end_chs, vis, status
            );
        }
        else if (loc == SDP_MEM_GPU)
        {
            grid_gpu(plan, subgrids, w_plane, subgrid_offset_u,
                    subgrid_offset_v, subgrid_offset_w, freq0_hz, dfreq_hz,
                    start_row, end_row, uvws, start_chs, end_chs, vis, status
            );
        }
    }

    // Accumulate remaining data from subgrids.
    for (int i = 0; i < plan->w_support; ++i)
    {
        // Perform w_subgrid_image /= plan->w_pattern
        sdp_gridder_scale_inv_array(
                w_subgrid_image, w_subgrid_image, w_pattern_ptr, 1, true, status
        );

        // Perform w_subgrid_image += ifft(subgrids[i])
        sdp_mem_copy_contents(
                fft_buffer,
                subgrids,
                0,
                num_elements_sg * i,
                num_elements_sg,
                status
        );
        sdp_fft_phase(fft_buffer, status);
        sdp_fft_exec(loc == SDP_MEM_GPU ? plan->fft_bwd_gpu : plan->fft_bwd,
                fft_buffer, fft_buffer, status
        );
#ifndef PHASE_PER_WTOWER
        sdp_fft_phase(fft_buffer, status);
#endif
        sdp_gridder_accumulate_scaled_arrays(
                w_subgrid_image, fft_buffer, 0, 0, false, status
        );
    }

    // Do phase shift
#ifdef PHASE_PER_WTOWER
    sdp_fft_phase(w_subgrid_image, status);
#endif

    // Return updated subgrid image.
    // Perform subgrid_image += (
    //     w_subgrid_image
    //     * plan->w_pattern ** (last_w_plane + plan->w_support // 2 - 1)
    //     * plan->subgrid_size**2
    // )
    // We don't need to multiply by subgrid_size**2,
    // because the iFFT output is already scaled by this.
    int exponent = last_w_plane + plan->w_support / 2 - 1;
    sdp_gridder_accumulate_scaled_arrays(
            subgrid_image,
            w_subgrid_image,
            w_pattern_ptr,
            exponent,
            true,
            status
    );

    // Update w-plane counter.
    #pragma omp atomic
    plan->num_w_planes[1] += num_w_planes;

    sdp_mem_free(w_subgrid_image);
    sdp_mem_free(subgrids);
    sdp_mem_free(fft_buffer);

    return num_gridded;
}


void sdp_gridder_wtower_uvw_grid_correct(
        sdp_GridderWtowerUVW* plan,
        sdp_Mem* facet,
        int facet_offset_l,
        int facet_offset_m,
        int w_offset,
        sdp_Error* status
)
{
    sdp_gridder_grid_correct_pswf(plan->proj,
            plan->w_step,
            plan->support,
            plan->w_support,
            facet,
            facet_offset_l,
            facet_offset_m,
            status
    );
    if (sdp_mem_is_complex(facet))
    {
        sdp_gridder_grid_correct_w_stack(plan->proj,
                plan->w_step,
                facet,
                facet_offset_l,
                facet_offset_m,
                w_offset,
                true,
                status
        );
    }
}


void sdp_gridder_wtower_uvw_free(sdp_GridderWtowerUVW* plan)
{
    if (!plan) return;
    sdp_mem_free(plan->uv_kernel);
    sdp_mem_free(plan->uv_kernel_gpu);
    sdp_mem_free(plan->w_kernel);
    sdp_mem_free(plan->w_kernel_gpu);
    sdp_mem_free(plan->w_pattern);
    sdp_mem_free(plan->w_pattern_gpu);
    free(plan);
}


int sdp_gridder_wtower_uvw_num_w_planes(
        const sdp_GridderWtowerUVW* plan,
        int gridding
)
{
    return (gridding >= 0 && gridding < 2) ? plan->num_w_planes[gridding] : 0;
}


int sdp_gridder_wtower_uvw_image_size_l(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.size_l;
}


int sdp_gridder_wtower_uvw_image_size_m(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.size_m;
}


int sdp_gridder_wtower_uvw_oversampling(const sdp_GridderWtowerUVW* plan)
{
    return plan->oversampling;
}


double sdp_gridder_wtower_uvw_shear_u(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.shear_u;
}


double sdp_gridder_wtower_uvw_shear_v(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.shear_v;
}


int sdp_gridder_wtower_uvw_subgrid_size(const sdp_GridderWtowerUVW* plan)
{
    return plan->subgrid_size;
}


int sdp_gridder_wtower_uvw_support(const sdp_GridderWtowerUVW* plan)
{
    return plan->support;
}


double sdp_gridder_wtower_uvw_theta_l(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.theta_l;
}


double sdp_gridder_wtower_uvw_theta_m(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.theta_m;
}


double sdp_gridder_wtower_uvw_shift_l(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.shift_l;
}


double sdp_gridder_wtower_uvw_shift_m(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.shift_m;
}


double sdp_gridder_wtower_uvw_shift_n(const sdp_GridderWtowerUVW* plan)
{
    return plan->proj.shift_n;
}


int sdp_gridder_wtower_uvw_w_oversampling(const sdp_GridderWtowerUVW* plan)
{
    return plan->w_oversampling;
}


double sdp_gridder_wtower_uvw_w_step(const sdp_GridderWtowerUVW* plan)
{
    return plan->w_step;
}


int sdp_gridder_wtower_uvw_w_support(const sdp_GridderWtowerUVW* plan)
{
    return plan->w_support;
}
