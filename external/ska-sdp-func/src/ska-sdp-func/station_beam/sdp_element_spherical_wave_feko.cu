/* See the LICENSE file at the top-level directory of this distribution. */

#include <cmath>

#include <thrust/complex.h>

#include "ska-sdp-func/math/sdp_legendre_polynomial.h"
#include "ska-sdp-func/utility/sdp_device_wrapper.h"

using thrust::complex;

// Post-2019 definition.
#define ETA_0 376.730313668


// Returns the imaginary unit raised to an integer power 'n'.
template<typename T>
__device__ static inline complex<T> ipow(int n)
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
    return complex<T>(0, 0); // Unreachable.
}


template<typename T>
__global__ void sdp_spherical_wave_pattern_feko(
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
    const int i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i >= num_points) return;
    #define NP(m) workspace[(m) * num_points + i]
    const T sqrt_fac = sqrt(ETA_0 / (2 * M_PI));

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
        const T cos_phi[2] = {cos(phi_[0]), cos(phi_[1])};
        const T sin_phi[2] = {sin(phi_[0]), sin(phi_[1])};
        const T cos_theta = cos(theta_), sin_theta = sin(theta_);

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
    #undef NP
}

SDP_CUDA_KERNEL(sdp_spherical_wave_pattern_feko<float>)
SDP_CUDA_KERNEL(sdp_spherical_wave_pattern_feko<double>)
