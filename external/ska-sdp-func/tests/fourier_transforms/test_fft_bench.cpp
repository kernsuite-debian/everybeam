#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "ska-sdp-func/fourier_transforms/sdp_fft.h"
#include "ska-sdp-func/fourier_transforms/sdp_fft_padded_size.h"
#include "ska-sdp-func/grid_data/sdp_grid_wstack_wtower.h"
#include "ska-sdp-func/grid_data/sdp_gridder_direct.h"
#include "ska-sdp-func/grid_data/sdp_gridder_utils.h"
#include "ska-sdp-func/grid_data/sdp_gridder_wtower_height.h"
#include "ska-sdp-func/grid_data/sdp_gridder_wtower_uvw.h"
#include "ska-sdp-func/utility/sdp_logging.h"
#include "ska-sdp-func/utility/sdp_mem.h"
#include "ska-sdp-func/utility/sdp_mem_view.h"
#include "ska-sdp-func/utility/sdp_timer.h"

#define CHECK_RESULTS


template<typename T>
static inline void swap_values(T& a, T& b)
{
    T temp = a;
    a = b;
    b = temp;
}


template<typename DATA_TYPE>
static void fft_shift(sdp_Mem* data, sdp_Error* status, int variant)
{
    if (*status) return;
    sdp_MemViewCpu<DATA_TYPE, 2> data_;
    sdp_mem_check_and_view(data, &data_, status);
    const int rows = (int) data_.shape[0];
    const int cols = (int) data_.shape[1];
    const int half_rows = rows / 2;
    const int half_cols = cols / 2;

    // Swap quadrants: 1 with 3, and 2 with 4 for even-sized arrays.

    if (variant == 0)
    {
        SDP_PARALLEL_FOR_PRAGMA
        for (int i = 0; i < half_rows; ++i)
        {
            std::swap_ranges(&data_(i, 0), &data_(i, half_cols),
                    &data_(i + half_rows, half_cols)
            );
        }
        for (int i = 0; i < half_rows; ++i)
        {
            std::swap_ranges(&data_(i + half_rows, 0),
                    &data_(i + half_rows, half_cols), &data_(i, half_cols)
            );
        }
    }
    if (variant == 1)
    {
        SDP_PARALLEL_FOR_PRAGMA
        for (int i = 0; i < half_rows; ++i)
        {
            for (int j = 0; j < half_cols; ++j)
            {
                // Swap (i, j) with (i + half_rows, j + half_cols)
                swap_values(data_(i, j), data_(i + half_rows, j + half_cols));
            }
            for (int j = 0; j < half_cols; ++j)
            {
                // Swap (i, j + half_cols) with (i + half_rows, j)
                swap_values(data_(i, j + half_cols), data_(i + half_rows, j));
            }
        }
    }
    // Handle odd-sized arrays.
    if (rows % 2 != 0)
    {
        for (int j = 0; j < half_cols; ++j)
        {
            // Swap middle row's left and right parts.
            swap_values(data_(half_rows, j), data_(half_rows, j + half_cols));
        }
    }
    if (cols % 2 != 0)
    {
        for (int i = 0; i < half_rows; ++i)
        {
            // Swap middle column's top and bottom parts.
            swap_values(data_(i, half_cols), data_(i + half_rows, half_cols));
        }
    }
}


void check_result(
        sdp_Mem* out,
        int size
)
{
#ifdef CHECK_RESULTS
    sdp_Error status = SDP_SUCCESS;
    if (sdp_mem_type(out) == SDP_MEM_COMPLEX_DOUBLE)
    {
        sdp_MemViewCpu<std::complex<double>, 2> out_;
        sdp_mem_check_and_view(out, &out_, &status);

        for (int y = 0; y < size; y++)
        {
            for (int x = 0; x < size; x++)
            {
                const std::complex<double> expected(
                        size * size * (x == size / 2 && y == size / 2),
                        0
                );
                if (out_(y, x) != expected)
                {
                    SDP_LOG_ERROR(
                            "Double mismatch at (%d/%d): %g%+gj != %g%+gj",
                            y,
                            x,
                            out_(y, x).real(),
                            out_(y, x).imag(),
                            expected.real(),
                            expected.imag()
                    );
                }
            }
        }
    }
    else
    {
        sdp_MemViewCpu<std::complex<float>, 2> out_;
        sdp_mem_check_and_view(out, &out_, &status);

        for (int y = 0; y < size; y++)
        {
            for (int x = 0; x < size; x++)
            {
                const std::complex<float> expected(
                        size * size * (x == size / 2 && y == size / 2),
                        0
                );
                if (out_(y, x) != expected)
                {
                    SDP_LOG_ERROR("Float mismatch at (%d/%d): %g%+gj != %g%+gj",
                            y, x, out_(y, x).real(), out_(y, x).imag(),
                            expected.real(), expected.imag()
                    );
                }
            }
        }
    }
#endif
}


void test_shifted_fft(
        int size,
        int padding,
        int repeats,
        bool use_fft_shift,
        sdp_MemType data_type,
        int variant
)
{
    sdp_Error status = SDP_SUCCESS;

    // Create padded arrays
    int64_t shape[2] = {size, size};
    int64_t pad[2] = {0, padding};
    sdp_Mem* out = sdp_mem_create_padded(data_type,
            SDP_MEM_CPU,
            2,
            shape,
            pad,
            &status
    );
    sdp_Mem* in = sdp_mem_create_padded(data_type,
            SDP_MEM_CPU,
            2,
            shape, pad,
            &status
    );

    sdp_mem_set_value(out, 1, &status);
    sdp_mem_set_value(in, 1, &status);

    // Create Fourier transformation plan
    sdp_Fft* fft = sdp_fft_create(in, out, 2, false, &status);
    if (status) exit(1);

    // Execute
    if (!use_fft_shift)
    {
        for (int i = 0; i < repeats; i++)
        {
#ifdef CHECK_RESULTS
            sdp_mem_set_value(in, 1, &status);
#endif
            sdp_fft_phase(in, &status);
            sdp_fft_exec(fft, in, out, &status);
            sdp_fft_phase(out, &status);
            check_result(out, size);
        }
    }
    else if (data_type == SDP_MEM_COMPLEX_DOUBLE)
    {
        for (int i = 0; i < repeats; i++)
        {
#ifdef CHECK_RESULTS
            sdp_mem_set_value(in, 1, &status);
#endif
            fft_shift<std::complex<double> >(in, &status, variant);
            sdp_fft_exec(fft, in, out, &status);
            fft_shift<std::complex<double> >(out, &status, variant);
            check_result(out, size);
        }
    }
    else
    {
        for (int i = 0; i < repeats; i++)
        {
#ifdef CHECK_RESULTS
            sdp_mem_set_value(in, 1, &status);
#endif
            fft_shift<std::complex<float> >(in, &status, variant);
            sdp_fft_exec(fft, in, out, &status);
            fft_shift<std::complex<float> >(out, &status, variant);
            check_result(out, size);
        }
    }

    sdp_mem_free(in);
    sdp_mem_free(out);
    sdp_fft_free(fft);
}


int main(int argc, const char* argv[])
{
    SDP_TMR_CREATE("test_fft", SDP_TIMER_NATIVE, 1);

    int repeats = 1;
    if (argc > 1)
    {
        repeats = std::atoi(argv[1]);
    }

    const int MIN_SIZE = 256;
    const int MAX_SIZE = 1024;

    for (int rep = 0; rep < 1; rep++)
    {
        for (int variant = -1; variant <= 1; variant++)
        {
            std::string fft_shift_name =
                    std::string("variant=")
                    + std::to_string(variant);
            SDP_TMR_PUSH(fft_shift_name.c_str());

            SDP_TMR_PUSH("complex_double");
            for (int size = MIN_SIZE; size <= MAX_SIZE; size *= 2)
            {
                std::string size_name = "size=" + std::to_string(size);
                SDP_TMR_PUSH(size_name.c_str());
                for (int padding = 0; padding <= 8; padding += 1)
                {
                    std::string pad_name = "padding=" + std::to_string(padding);
                    SDP_TMR_PUSH(pad_name.c_str());
                    test_shifted_fft(size,
                            padding,
                            repeats * (MAX_SIZE / size) * (MAX_SIZE / size),
                            variant >= 0,
                            SDP_MEM_COMPLEX_DOUBLE,
                            variant
                    );
                    SDP_TMR_POP;
                }
                SDP_TMR_POP;
            }
            SDP_TMR_POP;

            SDP_TMR_PUSH("complex_float");
            for (int size = MIN_SIZE; size <= MAX_SIZE; size *= 2)
            {
                std::string size_name = "size=" + std::to_string(size);
                SDP_TMR_PUSH(size_name.c_str());
                for (int padding = 0; padding <= 16; padding += 2)
                {
                    std::string pad_name = "padding=" + std::to_string(padding);
                    SDP_TMR_PUSH(pad_name.c_str());
                    test_shifted_fft(size,
                            padding,
                            2 * repeats * (MAX_SIZE / size) * (MAX_SIZE / size),
                            variant >= 0,
                            SDP_MEM_COMPLEX_FLOAT,
                            variant
                    );
                    SDP_TMR_POP;
                }
                SDP_TMR_POP;
            }
            SDP_TMR_POP;
            SDP_TMR_POP;
        }
    }
    SDP_TMR_REPORT;
    SDP_TMR_FREE;

    return 0;
}
