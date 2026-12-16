/* See the LICENSE file at the top-level directory of this distribution. */

#ifdef __cplusplus

#include <cfloat>


/* Deprecated function. */


/* out0 is P_l^m(cos_theta),
 * out1 is P_l^m(cos_theta) / sin_theta,
 * out2 is d/d(cos_theta){P_l^m(cos_theta)} * sin_theta. */
template<typename FP>
void sdp_legendre2(
        int l,
        int m,
        FP cos_t,
        FP sin_t,
        FP& out0,
        FP& out1,
        FP& out2
)
{
    FP p0 = (FP) 1, p1 = (FP) 0;
    if (m > 0)
    {
        FP fact = (FP) 1;
        for (int i = 1; i <= m; ++i)
        {
            p0 *= (-fact) * sin_t;
            fact += (FP) 2;
        }
    }
    out0 = cos_t * (2 * m + 1) * p0;
    if (l == m)
    {
        p1 = out0;
        out0 = p0;
    }
    else
    {
        p1 = out0;
        for (int i = m + 2; i <= l + 1; ++i)
        {
            out0 = p1;
            p1 = ((2 * i - 1) * cos_t * out0 - (i + m - 1) * p0) / (i - m);
            p0 = out0;
        }
    }
    if (sin_t != (FP) 0)
    {
        // BOTH of these are divides.
        out1 = out0 / sin_t;
        out2 = (cos_t * out0 * (l + 1) - p1 * (l - m + 1)) / sin_t;
    }
    else
    {
        out1 = out2 = (FP) 0;
    }
}


/*
 * Compute fully-normalized associated Legendre functions following
 * the MATLAB legendre implementation with normalize = "norm".
 *
 * Parameters:
 *   n                : degree (>= 1).
 *   num_points       : maximum number of points in output array.
 *   idx_point        : index of point in output array.
 *   cos_theta        : point (x) at which to evaluate Legendre function.
 *   sin_theta        : complementary value, sqrt(1 - x^2).
 *   root_n           : precomputed values, sqrt(0:2n); length (2 * n + 1).
 *   y                : output array, must be preallocated with size
 *                      (n + 1) * num_points, stored as
 *                      y[m * num_points + idx_point] = P_m(x_i), m = 0..n
 */
template<typename FP>
#ifdef __CUDACC__
__device__
#endif


void sdp_legendre_norm(
        const int n,
        const int num_points,
        const int idx_point,
        const FP cos_theta,
        const FP sin_theta,
        const FP* root_n,
        FP* y
)
{
    #define P(m) y[(m) * num_points + idx_point]
    const FP tol = sqrt(FLT_MIN);
    const FP root_n_plus_half = sqrt(n + 0.5);
    const FP twocot = sin_theta > 0.0 ? -2.0 * cos_theta / sin_theta : 0.0;
    const FP sn = sin_theta == 0.0 ? 0.0 : (
                    (n % 2 == 0) ? pow(sin_theta, n) : -pow(sin_theta, n)
                );

    /* Clear workspace. */
    for (int m = 0; m <= n; ++m)
    {
        P(m) = 0.0;
    }

    /* Underflow branch: used only when cos_theta is very very close to 1. */
    if (sin_theta > 0.0 && fabs(sn) <= tol)
    {
        static const FP tstart = FLT_EPSILON;
        const FP v = 9.2 - log(tol) / (n * sin_theta);
        const FP w = 1.0 / log(v);
        const FP m1d = 1.0 + n * sin_theta * v * w * (
            1.0058 + w * (3.819 - w * 12.173)
        );
        int m1 = (int) floor(m1d);
        if (m1 < 1) m1 = 1;
        if (m1 > n) m1 = n;
        const FP sgn_m1 = ((m1 % 2) == 1) ? 1.0 : -1.0;
        const FP sgn_n1 = (((n + 1) % 2) == 1) ? 1.0 : -1.0;
        P(m1 - 1) = (cos_theta < 0.0) ? (sgn_n1 * tstart) : (sgn_m1 * tstart);
        FP sumsq = tol;
        for (int m = m1 - 2; m >= 0; --m)
        {
            const FP a = (m + 1) * twocot * P(m + 1);
            const FP b = root_n[n + m + 2] * root_n[n - m - 1] * P(m + 2);
            P(m) = (a - b) / (root_n[n + m + 1] * root_n[n - m]);
            sumsq += P(m) * P(m);
        }
        const FP scale = 1.0 / sqrt(2.0 * sumsq - P(0) * P(0));
        for (int r = 0; r <= m1; ++r)
        {
            P(r) *= scale;
        }
    }

    /* Non-underflow branch. */
    if (cos_theta != 1.0 && fabs(sn) >= tol)
    {
        FP c = 1.0;
        for (int k = 1; k <= n; ++k)
        {
            c *= (1.0 - 1.0 / (2.0 * k));
        }
        P(n) = sqrt(c) * sn;
        P(n - 1) = P(n) * twocot * (FP) n / root_n[2 * n];

        for (int m = n - 2; m >= 0; --m)
        {
            const FP a = (m + 1) * twocot * P(m + 1);
            const FP b = root_n[n + m + 2] * root_n[n - m - 1] * P(m + 2);
            P(m) = (a - b) / (root_n[n + m + 1] * root_n[n - m]);
        }
    }

    /* Polar case (cos_theta == +/- 1). */
    if (sin_theta == 0.0) P(0) = pow(cos_theta, n);

    /* Apply normalization. */
    for (int m = 0; m <= n; ++m)
    {
        const FP sgn = ((m % 2) == 0) ? 1.0 : -1.0;
        P(m) *= root_n_plus_half * sgn;
    }
    #undef P
}

#endif /* __cplusplus */
