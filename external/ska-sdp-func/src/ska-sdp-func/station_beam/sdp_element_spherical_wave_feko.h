/* See the LICENSE file at the top-level directory of this distribution. */

#ifndef SKA_SDP_PROC_FUNC_ELEMENT_SPH_WAVE_FEKO_H_
#define SKA_SDP_PROC_FUNC_ELEMENT_SPH_WAVE_FEKO_H_

/**
 * @file sdp_element_spherical_wave_feko.h
 */

#include "ska-sdp-func/utility/sdp_mem.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @defgroup element_func
 * @{
 */

/**
 * @brief
 * Evaluates an element beam using spherical wave coefficients (FEKO version).
 *
 * @details
 * This function evaluates an element using FEKO-compatible
 * spherical wave coefficients, at a set of source positions.
 *
 * @param num_points Number of source coordinates to use.
 * @param theta_rad Point position (modified) theta values in rad.
 * @param phi_x_rad Point position (modified) phi values for X, in rad.
 * @param phi_y_rad Point position (modified) phi values for Y, in rad.
 * @param n_max Maximum order of spherical wave.
 * @param root_n Pre-computed square roots, length 2 * \p n_max + 1.
 * @param use_ticra_convention If true, conjugate and scale coefficients
 *                             by sqrt(8 * pi), and index m-values according
 *                             to TICRA convention.
 * @param coeffs TE and TM mode coefficients for X and Y antennas.
 * @param workspace Pre-allocated array to use as workspace,
 *                  size ( \p n_max + 2 ) * \p num_points.
 * @param index_offset_element_beam Start offset into output array.
 * @param element_beam Output complex element beam array.
 * @param status Error status.
*/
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
);

/** @} */ /* End group element_func. */

#ifdef __cplusplus
}
#endif

#endif /* include guard */
