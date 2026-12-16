/* See the LICENSE file at the top-level directory of this distribution. */

/* Spherical wave evaluation method based on Matlab code by
 * David Davidson and Adrian Sutinjo. */

#include <complex>
#include <cstdlib>

#include "ska-sdp-func/math/sdp_legendre_polynomial.h"
#include "ska-sdp-func/math/sdp_math_macros.h"
#include "ska-sdp-func/station_beam/sdp_element_spherical_wave_feko.h"
#include "ska-sdp-func/utility/sdp_device_wrapper.h"
#include "ska-sdp-func/utility/sdp_logging.h"

using std::complex;
using std::conj;

// Post-2019 definition.
#define ETA_0 376.730313668


// Returns the imaginary unit raised to an integer power 'n'.
template<typename T>
inline complex<T> ipow(int n)
{
    switch (n & 3) // (n % 4, but faster)
    {
    case 0:
        return complex<T>(1, 0);
    case 1:
        return complex<T>(0, 1);
    case 2:
        return complex<T>(-1, 0);
    case 3:
        return complex<T>(0, -1);
    }
    return complex<T>(0, 0); // Unreachable.              /* LCOV_EXCL_LINE */
}


template<typename T>
void sdp_spherical_wave_pattern_feko(
        const int num_points,
        const T* theta,
        const T* phi_x,
        const T* phi_y,
        const int n_max,
        const T* root_n,
        const int use_ticra_convention,
        const complex<T>* coeffs,
        const T coeff_scale, // sqrt(8 * pi) in TICRA convention.
        T* workspace,
        const int offset,
        complex<T>* pattern
)
{
    #define NP(m) workspace[(m) * num_points + i]
    static const T sqrt_fac = sqrt(ETA_0 / (2 * M_PI));

    #pragma omp parallel for
    for (int i = 0; i < num_points; ++i)
    {
        complex<T> e_theta[2] = {complex<T>(0, 0), complex<T>(0, 0)};
        complex<T> e_phi[2] = {complex<T>(0, 0), complex<T>(0, 0)};
        T theta_ = theta[i];

        // Avoid divide-by-zero.
        if (theta_ < (T) 1e-5) theta_ = (T) 1e-5;
        const T phi_[2] = {phi_x[i], phi_y[i]};
        if (phi_[0] != phi_[0])
        {
            // Propagate NAN.
            e_theta[0] = e_phi[0] = complex<T>(phi_[0], phi_[0]);
            e_theta[1] = e_phi[1] = complex<T>(phi_[0], phi_[0]);
        }
        else
        {
            // Compute cos and sin of direction coordinate for each antenna.
            const T cos_phi[2] = {std::cos(phi_[0]), std::cos(phi_[1])};
            const T sin_phi[2] = {std::sin(phi_[0]), std::sin(phi_[1])};
            const T cos_theta = std::cos(theta_), sin_theta = std::sin(theta_);

            // Loop over degree of spherical wave.
            for (int n = 1; n <= n_max; ++n)
            {
                sdp_legendre_norm(
                        n, num_points, i, cos_theta, sin_theta, root_n,
                        workspace
                );
                NP(n + 1) = 0;
                const T sqrt_n = sqrt((T) n * (n + 1));
                const complex<T> i_n = ipow<T>(n);
                const complex<T> i_np1 = ipow<T>(n + 1);

                // Initialise cos(m phi), sin(m phi) for m = 0 at each antenna.
                T cos_m_phi[2] = {1, 1};
                T sin_m_phi[2] = {0, 0};

                // Loop over abs_m (0 to current n).
                for (int abs_m = 0; abs_m <= n; ++abs_m)
                {
                    // Constants that don't depend on m (only abs_m).
                    const T cmn_constant = sqrt(
                            (T) (n + abs_m + 1) * (n - abs_m)
                    );
                    const T np_1 = cmn_constant * NP(abs_m + 1);
                    const T np_ds = NP(abs_m) / sin_theta;
                    const T np_ds_abs_m = np_ds * abs_m * cos_theta;
                    const T np_diff = np_ds_abs_m - np_1;

                    // Do both +m and -m.
                    // Make sure abs_m == 0 is done only once!
                    const int repeat_max = (abs_m == 0) ? 1 : 2;
                    for (int repeat = 0; repeat < repeat_max; ++repeat)
                    {
                        const int m = (repeat == 0) ? abs_m : -abs_m;
                        const T sign = (m >= 0) ? 1 : ((m & 1) ? (T)-1 : (T)1);
                        const T np_ds_m = np_ds * m;
                        const int m_indx = use_ticra_convention ? -m : m;
                        const int j0 = 4 * (n * (n + 1) + m_indx - 1);

                        // Both antennas, X (a = 0) and Y (a = 1).
                        for (int a = 0; a < 2; ++a)
                        {
                            complex<T> te = 0, tm = 0;
                            if (use_ticra_convention)
                            {
                                te = coeff_scale * conj(coeffs[j0 + 2 * a + 0]);
                                tm = coeff_scale * conj(coeffs[j0 + 2 * a + 1]);
                            }
                            else
                            {
                                te = coeff_scale * coeffs[j0 + 2 * a + 0];
                                tm = coeff_scale * coeffs[j0 + 2 * a + 1];
                            }

                            // Construct e^(i m phi).
                            const T sin_m_phi_m = (
                                (m >= 0) ? sin_m_phi[a] : -sin_m_phi[a]
                            );
                            const complex<T> phi_const = (
                                complex<T>(cos_m_phi[a], sin_m_phi_m) *
                                (sign / sqrt_n)
                            );

                            // Magic lines from Matlab code (simplified).
                            e_theta[a] += phi_const * i_n * (
                                -np_ds_m * te + tm * np_diff
                            );
                            e_phi[a] += phi_const * i_np1 * (
                                np_ds_m * tm - te * np_diff
                            );
                        }
                    }

                    // Evaluate cos((m + 1) phi) and sin((m + 1) phi).
                    // Much faster than calling sin/cos(m phi) explicitly.
                    for (int a = 0; a < 2; ++a)
                    {
                        const T c = cos_m_phi[a];
                        const T s = sin_m_phi[a];
                        cos_m_phi[a] = cos_phi[a] * c - sin_phi[a] * s;
                        sin_m_phi[a] = sin_phi[a] * c + cos_phi[a] * s;
                    }
                }
            }
        }
        const int i_out = 4 * (i + offset);
        pattern[i_out + 0] = sqrt_fac * e_theta[0];
        pattern[i_out + 1] = sqrt_fac * e_phi[0];
        pattern[i_out + 2] = sqrt_fac * e_theta[1];
        pattern[i_out + 3] = sqrt_fac * e_phi[1];
    }
    #undef NP
}


void sdp_element_beam_spherical_wave_feko(
        int num_points,
        const sdp_Mem* theta_rad,
        const sdp_Mem* phi_x_rad,
        const sdp_Mem* phi_y_rad,
        int n_max,
        const sdp_Mem* root_n,
        int use_ticra_convention,
        const sdp_Mem* coeffs,
        sdp_Mem* workspace,
        int index_offset_element_beam,
        sdp_Mem* element_beam,
        sdp_Error* status
)
{
    if (*status) return;
    const int location = sdp_mem_location(element_beam);
    const int element_beam_is_complex4 = sdp_mem_is_complex4(element_beam);
    const sdp_MemType type = sdp_mem_type(element_beam);
    const double coeff_scale = use_ticra_convention ? sqrt(8. * M_PI) : 1.;
    const float coeff_scale_f = (float) coeff_scale;
    if (sdp_mem_location(theta_rad) != location ||
            sdp_mem_location(phi_x_rad) != location ||
            sdp_mem_location(phi_y_rad) != location ||
            sdp_mem_location(coeffs) != location)
    {
        *status = SDP_ERR_MEM_LOCATION;
        SDP_LOG_ERROR("Memory location mismatch");
        return;
    }
    if (!sdp_mem_is_complex(element_beam))
    {
        *status = SDP_ERR_DATA_TYPE;
        SDP_LOG_ERROR("Element beam array must be of complex type");
        return;
    }
    if (location == SDP_MEM_CPU)
    {
        if (element_beam_is_complex4)
        {
            if (type == SDP_MEM_COMPLEX_FLOAT)
            {
                sdp_spherical_wave_pattern_feko<float>(
                        num_points,
                        (const float*) sdp_mem_data_const(theta_rad),
                        (const float*) sdp_mem_data_const(phi_x_rad),
                        (const float*) sdp_mem_data_const(phi_y_rad),
                        n_max,
                        (const float*) sdp_mem_data_const(root_n),
                        use_ticra_convention,
                        (const complex<float>*) sdp_mem_data_const(coeffs),
                        coeff_scale_f,
                        (float*) sdp_mem_data(workspace),
                        index_offset_element_beam,
                        (complex<float>*) sdp_mem_data(element_beam)
                );
            }
            else if (type == SDP_MEM_COMPLEX_DOUBLE)
            {
                sdp_spherical_wave_pattern_feko<double>(
                        num_points,
                        (const double*) sdp_mem_data_const(theta_rad),
                        (const double*) sdp_mem_data_const(phi_x_rad),
                        (const double*) sdp_mem_data_const(phi_y_rad),
                        n_max,
                        (const double*) sdp_mem_data_const(root_n),
                        use_ticra_convention,
                        (const complex<double>*) sdp_mem_data_const(coeffs),
                        coeff_scale,
                        (double*) sdp_mem_data(workspace),
                        index_offset_element_beam,
                        (complex<double>*) sdp_mem_data(element_beam)
                );
            }
            else
            {
                *status = SDP_ERR_DATA_TYPE;
                SDP_LOG_ERROR("Unsupported data type");
            }
        }
        else // complex scalar output
        {
            *status = SDP_ERR_DATA_TYPE;
            SDP_LOG_ERROR("Unsupported data type");
        }
    }
    else if (location == SDP_MEM_GPU)
    {
        int is_dbl = 1;
        const uint64_t num_threads[] = {256, 1, 1};
        const uint64_t num_blocks[] = {
            (num_points + num_threads[0] - 1) / num_threads[0], 1, 1
        };
        const char* kernel_name = 0;
        if (element_beam_is_complex4)
        {
            if (type == SDP_MEM_COMPLEX_FLOAT)
            {
                kernel_name = "sdp_spherical_wave_pattern_feko<float>";
                is_dbl = 0;
            }
            else if (type == SDP_MEM_COMPLEX_DOUBLE)
            {
                kernel_name = "sdp_spherical_wave_pattern_feko<double>";
                is_dbl = 1;
            }
            else
            {
                *status = SDP_ERR_DATA_TYPE;
                SDP_LOG_ERROR("Unsupported data type");
            }
            const void* args[] = {
                &num_points,
                sdp_mem_gpu_buffer_const(theta_rad, status),
                sdp_mem_gpu_buffer_const(phi_x_rad, status),
                sdp_mem_gpu_buffer_const(phi_y_rad, status),
                &n_max,
                sdp_mem_gpu_buffer_const(root_n, status),
                &use_ticra_convention,
                sdp_mem_gpu_buffer_const(coeffs, status),
                (is_dbl ?
                    (const void*) &coeff_scale :
                    (const void*) &coeff_scale_f
                ),
                sdp_mem_gpu_buffer(workspace, status),
                &index_offset_element_beam,
                sdp_mem_gpu_buffer(element_beam, status)
            };
            sdp_launch_cuda_kernel(
                    kernel_name, num_blocks, num_threads, 0, 0, args, status
            );
        }
        else
        {
            *status = SDP_ERR_DATA_TYPE;
            SDP_LOG_ERROR("Unsupported data type");
        }
    }
}
