/* See the LICENSE file at the top-level directory of this distribution. */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cassert>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "ska-sdp-func/math/sdp_legendre_polynomial.h"
#include "ska-sdp-func/math/sdp_math_macros.h"
#include "ska-sdp-func/station_beam/sdp_element_spherical_wave_feko.h"
#include "ska-sdp-func/utility/sdp_logging.h"
#include "ska-sdp-func/utility/sdp_mem.h"
#include "ska-sdp-func/utility/sdp_timer.h"

using std::complex;
typedef complex<double> complexd;
typedef complex<float> complexf;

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
    return complex<T>(0, 0); // Unreachable.
}


template<typename T>
static void check_results(
        sdp_MemType type,
        const char* test_name,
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
        complex<T>* pattern,
        const sdp_Error* status
)
{
    #define NP(m) workspace[(m) * num_points + i]
    static const T sqrt_fac = sqrt(ETA_0 / (2 * M_PI));
    if (*status)
    {
        SDP_LOG_ERROR("%s: Test failed (error signalled)", test_name);
        return;
    }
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
                            complex<T> te, tm;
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
                            complex<T> phi_const = (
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
        e_theta[0] *= sqrt_fac;
        e_phi[0] *= sqrt_fac;
        e_theta[1] *= sqrt_fac;
        e_phi[1] *= sqrt_fac;
        for (int a = 0; a < 2; ++a)
        {
            const int idx = i_out + a * 2;
            const double a_t_r = pattern[idx + 0].real();
            const double a_t_i = pattern[idx + 0].imag();
            const double a_p_r = pattern[idx + 1].real();
            const double a_p_i = pattern[idx + 1].imag();
            const double t_r = e_theta[a].real();
            const double t_i = e_theta[a].imag();
            const double p_r = e_phi[a].real();
            const double p_i = e_phi[a].imag();
            const double tol = (type == SDP_MEM_FLOAT) ? 3e-2 : 1e-10;
            if (fabs(a_t_r - t_r) > fabs(tol * t_r))
            {
                printf("e_theta[%d].r, i_out=%d, act=%.5f, exp=%.5f\n",
                        a, i_out, a_t_r, t_r
                );
                exit(1);
            }
            if (fabs(a_t_i - t_i) > fabs(tol * t_i))
            {
                printf("e_theta[%d].i, i_out=%d, act=%.5f, exp=%.5f\n",
                        a, i_out, a_t_i, t_i
                );
                exit(1);
            }
            if (fabs(a_p_r - p_r) > fabs(tol * p_r))
            {
                printf("e_phi[%d].r, i_out=%d, act=%.5f, exp=%.5f\n",
                        a, i_out, a_p_r, p_r
                );
                exit(1);
            }
            if (fabs(a_p_i - p_i) > fabs(tol * p_i))
            {
                printf("e_phi[%d].i, i_out=%d, act=%.5f, exp=%.5f\n",
                        a, i_out, a_p_i, p_i
                );
                exit(1);
            }
        }
    }
    SDP_LOG_INFO("%s: Test passed", test_name);
    #undef NP
}


static void run_and_check(
        const char* test_name,
        bool expect_pass,
        sdp_MemType data_type,
        sdp_MemLocation in_location,
        sdp_MemLocation out_location,
        sdp_Error* status
)
{
    // Generate test data and copy to specified location.
    const sdp_MemType cplx = (sdp_MemType)(data_type | SDP_MEM_COMPLEX);

    // Coordinates.
    const int64_t num_points = 1000;
    sdp_Mem* theta = sdp_mem_create(
            data_type, SDP_MEM_CPU, 1, &num_points, status
    );
    sdp_Mem* phi_x = sdp_mem_create(
            data_type, SDP_MEM_CPU, 1, &num_points, status
    );
    sdp_Mem* phi_y = sdp_mem_create(
            data_type, SDP_MEM_CPU, 1, &num_points, status
    );
    sdp_mem_random_fill(theta, status);
    sdp_mem_random_fill(phi_x, status);
    sdp_mem_random_fill(phi_y, status);
    sdp_Mem* in_theta = sdp_mem_create_copy(theta, in_location, status);
    sdp_Mem* in_phi_x = sdp_mem_create_copy(phi_x, in_location, status);
    sdp_Mem* in_phi_y = sdp_mem_create_copy(phi_y, in_location, status);

    // Coefficients.
    const int l_max = 35;
    const int num_coeffs = (l_max + 1) * (l_max + 1) - 1;
    const int64_t coeff_shape[] = {num_coeffs, 4};
    const int64_t root_n_length = 2 * l_max + 1;
    sdp_Mem* coeffs = sdp_mem_create(cplx, SDP_MEM_CPU, 2, coeff_shape, status);
    const int64_t workspace_shape[] = {l_max + 2, num_points};
    sdp_Mem* workspace = sdp_mem_create(
            data_type, in_location, 2, workspace_shape, status
    );
    sdp_Mem* workspace_cpu = sdp_mem_create(
            data_type, SDP_MEM_CPU, 2, workspace_shape, status
    );
    sdp_Mem* root_n_cpu = sdp_mem_create(
            data_type, SDP_MEM_CPU, 1, &root_n_length, status
    );
    sdp_mem_clear_contents(workspace, status);
    if (data_type == SDP_MEM_DOUBLE)
    {
        complexd* coe = (complexd*) sdp_mem_data(coeffs);
        double* root_n = (double*) sdp_mem_data(root_n_cpu);
        for (int degree = 1, i_coeff = 0; degree <= l_max; ++degree)
        {
            for (int order = -degree; order <= degree; ++order, i_coeff += 4)
            {
                coe[i_coeff + 0] = complexd(1.23 * degree, -0.12 * order);
                coe[i_coeff + 1] = complexd(1.45 * degree, 0.24 * order);
                coe[i_coeff + 2] = complexd(-1.67 * degree, -0.36 * order);
                coe[i_coeff + 3] = complexd(1.89 * degree, 0.48 * order);
            }
        }
        for (int i = 0; i < (int) root_n_length; ++i)
        {
            root_n[i] = sqrt((double) i);
        }
    }
    else
    {
        complexf* coe = (complexf*) sdp_mem_data(coeffs);
        float* root_n = (float*) sdp_mem_data(root_n_cpu);
        for (int degree = 1, i_coeff = 0; degree <= l_max; ++degree)
        {
            for (int order = -degree; order <= degree; ++order, i_coeff += 4)
            {
                coe[i_coeff + 0] = complexf(1.23 * degree, -0.12 * order);
                coe[i_coeff + 1] = complexf(1.45 * degree, 0.24 * order);
                coe[i_coeff + 2] = complexf(-1.67 * degree, -0.36 * order);
                coe[i_coeff + 3] = complexf(1.89 * degree, 0.48 * order);
            }
        }
        for (int i = 0; i < (int) root_n_length; ++i)
        {
            root_n[i] = sqrt((float) i);
        }
    }
    sdp_Mem* in_coeffs = sdp_mem_create_copy(coeffs, in_location, status);
    sdp_Mem* root_n = sdp_mem_create_copy(root_n_cpu, in_location, status);

    // Output beam array.
    const int64_t data_shape[] = {num_points, 4};
    sdp_Mem* beam = sdp_mem_create(cplx, out_location, 2, data_shape, status);
    sdp_mem_clear_contents(beam, status);

    // Call the function to test.
    const int use_ticra_convention = 0;
    SDP_LOG_INFO("Running test: %s", test_name);
    sdp_Timer* timer = sdp_timer_create((sdp_TimerType) out_location);
    sdp_timer_resume(timer);
    sdp_element_beam_spherical_wave_feko(
            (int) num_points, in_theta, in_phi_x, in_phi_y, l_max, root_n,
            use_ticra_convention, in_coeffs, workspace, 0, beam, status
    );
    SDP_LOG_DEBUG(
            "sdp_element_beam_spherical_wave_feko(): %.4g sec "
            "for %d points at l_max=%d",
            sdp_timer_elapsed(timer), num_points, l_max
    );
    sdp_timer_free(timer);

    // Copy the output for checking.
    sdp_Mem* out_beam = sdp_mem_create_copy(beam, SDP_MEM_CPU, status);

    // Check output only if test is expected to pass.
    if (expect_pass)
    {
        if (data_type == SDP_MEM_DOUBLE)
        {
            check_results<double>(
                    data_type,
                    test_name,
                    num_points,
                    (double*) sdp_mem_data(theta),
                    (double*) sdp_mem_data(phi_x),
                    (double*) sdp_mem_data(phi_y),
                    l_max,
                    (double*) sdp_mem_data(root_n_cpu),
                    use_ticra_convention,
                    (complex<double>*) sdp_mem_data(coeffs),
                    1.0,
                    (double*) sdp_mem_data(workspace_cpu),
                    0,
                    (complex<double>*) sdp_mem_data(out_beam),
                    status
            );
        }
        else
        {
            check_results<float>(
                    data_type,
                    test_name,
                    num_points,
                    (float*) sdp_mem_data(theta),
                    (float*) sdp_mem_data(phi_x),
                    (float*) sdp_mem_data(phi_y),
                    l_max,
                    (float*) sdp_mem_data(root_n_cpu),
                    use_ticra_convention,
                    (complex<float>*) sdp_mem_data(coeffs),
                    1.0f,
                    (float*) sdp_mem_data(workspace_cpu),
                    0,
                    (complex<float>*) sdp_mem_data(out_beam),
                    status
            );
        }
    }
    sdp_mem_ref_dec(theta);
    sdp_mem_ref_dec(in_theta);
    sdp_mem_ref_dec(phi_x);
    sdp_mem_ref_dec(in_phi_x);
    sdp_mem_ref_dec(phi_y);
    sdp_mem_ref_dec(in_phi_y);
    sdp_mem_ref_dec(coeffs);
    sdp_mem_ref_dec(in_coeffs);
    sdp_mem_ref_dec(beam);
    sdp_mem_ref_dec(out_beam);
    sdp_mem_ref_dec(workspace_cpu);
    sdp_mem_ref_dec(workspace);
    sdp_mem_ref_dec(root_n_cpu);
    sdp_mem_ref_dec(root_n);
}


int main()
{
    // Happy paths.
    {
        sdp_Error status = SDP_SUCCESS;
        run_and_check("CPU, double precision", true,
                SDP_MEM_DOUBLE,
                SDP_MEM_CPU, SDP_MEM_CPU, &status
        );
        assert(status == SDP_SUCCESS);
    }
    {
        sdp_Error status = SDP_SUCCESS;
        run_and_check("CPU, single precision", true,
                SDP_MEM_FLOAT,
                SDP_MEM_CPU, SDP_MEM_CPU, &status
        );
        assert(status == SDP_SUCCESS);
    }
#ifdef SDP_HAVE_CUDA
    {
        sdp_Error status = SDP_SUCCESS;
        run_and_check("GPU, double precision", true,
                SDP_MEM_DOUBLE,
                SDP_MEM_GPU, SDP_MEM_GPU, &status
        );
        assert(status == SDP_SUCCESS);
    }
    {
        sdp_Error status = SDP_SUCCESS;
        run_and_check("GPU, single precision", true,
                SDP_MEM_FLOAT,
                SDP_MEM_GPU, SDP_MEM_GPU, &status
        );
        assert(status == SDP_SUCCESS);
    }
#endif

    return 0;
}
