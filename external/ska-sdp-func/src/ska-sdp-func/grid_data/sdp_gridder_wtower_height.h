/* See the LICENSE file at the top-level directory of this distribution. */

#ifndef SDP_GRIDDER_WTOWER_HEIGHT_H_
#define SDP_GRIDDER_WTOWER_HEIGHT_H_

/**
 * @file sdp_gridder_wtower_height.h
 */

#include "ska-sdp-func/grid_data/sdp_gridder_utils.h"
#include "ska-sdp-func/utility/sdp_mem.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Find the maximum w-tower height for a given configuration.
 *
 * This function is ported from the implementation provided
 * in Peter Wortmann's subgrid_imaging Jupyter notebook.
 *
 * Note that the image size supplied does not need to be the same as the
 * final image - and for performance reasons you might want to use a
 * smaller image size. Smaller images generally yield somewhat higher
 * errors (the errors "wrap around"). Using about ~twice the subgrid size
 * as the image size generally means that you will be underestimating the
 * viable w-tower height by only a few percents.
 *
 * @param proj Image grid projection to assume
 * @param subgrid_size Sub-grid size in pixels.
 * @param w_step Spacing between w-tpower planes.
 * @param w_max Maximum height to consider for w-towers.
 * @param support Kernel support size in (u, v).
 * @param oversampling Oversampling factor for uv-kernel.
 * @param w_support Support size in w.
 * @param w_oversampling Oversampling factor for w-kernel.
 * @param fov_l Total image size in direction cosines along l-axis.
 * @param fov_m Total image size in direction cosines along m-axis.
 * @param subgrid_frac Fraction of subgrid size that should be used.
 * @param num_samples Number of samples in u and v (if 0, defaults to 3).
 * @param target_err Optional target error (if 0, aim for twice
 *    as much error as gridder has in image centre).
 * @param status Error status.
 */
int sdp_gridder_determine_max_w_tower_height(
        sdp_GridProjection proj,
        int subgrid_size,
        double w_step,
        double w_max,
        int support,
        int oversampling,
        int w_support,
        int w_oversampling,
        double fov_l,
        double fov_m,
        double subgrid_frac,
        int num_samples,
        double target_err,
        sdp_Error* status
);

/**
 * @brief Generate a worst-case image to evaluate gridder accuracy.
 *
 * The supplied image must be square, and of complex type.
 *
 * @param theta Total (padded) image size in direction cosines.
 * @param fov Total image size in direction cosines.
 * @param image Image to fill.
 * @param status Error status.
 */
void sdp_gridder_worst_case_image(
        double theta_l,
        double theta_m,
        double fov_l,
        double fov_m,
        sdp_Mem* image,
        sdp_Error* status
);

#ifdef __cplusplus
}
#endif

#endif /* include guard */
