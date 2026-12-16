// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef SCHAAPCOMMON_FFT_COMPOSITEFFT_H_
#define SCHAAPCOMMON_FFT_COMPOSITEFFT_H_

#include <fftw3.h>

#include "../threading/staticfor.h"

namespace schaapcommon::math {
void FftR2CComposite(fftwf_plan plan_r2c, fftwf_plan plan_c2c, size_t image_height,
                     size_t image_width, const float* in, fftwf_complex* out,
                     schaapcommon::StaticFor<size_t>& loop);

void FftC2RComposite(fftwf_plan plan_c2c, fftwf_plan plan_c2r, size_t image_height,
                     size_t image_width, const fftwf_complex* in, float* out,
                     schaapcommon::StaticFor<size_t>& loop);
}  // namespace schaapcommon::math

#endif
