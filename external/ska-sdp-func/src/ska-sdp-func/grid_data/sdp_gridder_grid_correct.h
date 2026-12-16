/* See the LICENSE file at the top-level directory of this distribution. */

#ifndef SDP_GRIDDER_GRID_CORRECT_H_
#define SDP_GRIDDER_GRID_CORRECT_H_

/**
 * @file sdp_gridder_grid_correct.h
 */

#include "ska-sdp-func/grid_data/sdp_gridder_utils.h"
#include "ska-sdp-func/utility/sdp_mem.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Apply grid correction for the PSWF.
 *
 * @param proj Grid projection of image
 * @param w_step Spacing between w-planes.
 * @param support Kernel support size in (u, v).
 * @param w_support Support size in w.
 * @param facet Image facet (may be complex).
 * @param facet_offset_l Offset of facet centre in l, relative to image centre.
 * @param facet_offset_m Offset of facet centre in m, relative to image centre.
 * @param status Error status.
 */
void sdp_gridder_grid_correct_pswf(
        sdp_GridProjection proj,
        double w_step,
        int support,
        int w_support,
        sdp_Mem* facet,
        int facet_offset_l,
        int facet_offset_m,
        sdp_Error* status
);

/**
 * @brief Apply w-correction to allow for w-stacking.
 *
 * @param proj Grid projection of image
 * @param w_step Spacing between w-planes.
 * @param facet Complex image facet.
 * @param facet_offset_l Offset of facet centre in l, relative to image centre.
 * @param facet_offset_m Offset of facet centre in m, relative to image centre.
 * @param w_offset Offset in w, to allow for w-stacking.
 * @param inverse If true, apply inverse w-correction.
 * @param status Error status.
 */
void sdp_gridder_grid_correct_w_stack(
        sdp_GridProjection proj,
        double w_step,
        sdp_Mem* facet,
        int facet_offset_l,
        int facet_offset_m,
        int w_offset,
        int inverse,
        sdp_Error* status
);

#ifdef __cplusplus
}
#endif

#endif /* include guard */
