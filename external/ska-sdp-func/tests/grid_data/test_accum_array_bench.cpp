#include <string>

#include "ska-sdp-func/grid_data/sdp_gridder_utils.h"
#include "ska-sdp-func/utility/sdp_logging.h"
#include "ska-sdp-func/utility/sdp_mem.h"
#include "ska-sdp-func/utility/sdp_mem_view.h"
#include "ska-sdp-func/utility/sdp_timer.h"

#ifdef SDP_HAVE_MKL
#include "mkl.h"
#endif


void test_accum_array(
        int size,
        int exponent,
        bool accum,
        bool in2_abs_is_1,
        sdp_MemType sg_type,
        sdp_MemType data_type,
        sdp_MemType pattern_type,
        int repeats
)
{
    int64_t shape[2] = {size, size};
    sdp_Error status = SDP_SUCCESS;

    // Create subgrid
    sdp_Mem* out = sdp_mem_create(sg_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_Mem* in1 = sdp_mem_create(data_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_Mem* in2 = sdp_mem_create(pattern_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_mem_set_value(out, 1, &status);
    sdp_mem_set_value(in1, 1, &status);
    sdp_mem_set_value(in2, -1, &status);
    if (status) exit(1);

    // Test accumulation
    if (accum)
    {
        for (int i = 0; i < repeats; i++)
        {
            sdp_gridder_accumulate_scaled_arrays(out,
                    in1,
                    in2,
                    exponent,
                    in2_abs_is_1,
                    &status
            );
        }
    }
    else
    {
        for (int i = 0; i < repeats; i++)
        {
            // This function divides, so use negative exponent to make it easier to compare
            sdp_gridder_scale_inv_array(out,
                    in1,
                    in2,
                    -exponent,
                    in2_abs_is_1,
                    &status
            );
        }
    }

    sdp_mem_free(out);
    sdp_mem_free(in1);
    sdp_mem_free(in2);
}


#ifdef SDP_HAVE_MKL


void test_accum_array_mkl(
        int size,
        sdp_MemType sg_type,
        sdp_MemType data_type,
        sdp_MemType pattern_type,
        int repeats
)
{
    int64_t shape[2] = {size, size};
    sdp_Error status = SDP_SUCCESS;

    // Create subgrid
    sdp_Mem* out = sdp_mem_create(sg_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_Mem* in1 = sdp_mem_create(data_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_Mem* in2 = sdp_mem_create(pattern_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_mem_set_value(out, 1, &status);
    sdp_mem_set_value(in1, 1, &status);
    sdp_mem_set_value(in2, -1, &status);
    if (status) exit(1);

    if (sg_type == SDP_MEM_COMPLEX_FLOAT)
    {
        for (int i = 0; i < repeats; i++)
        {
            vmcMul(
                    size * size,
                    (const MKL_Complex8*) sdp_mem_data_const(in1),
                    (const MKL_Complex8*) sdp_mem_data_const(in2),
                    (MKL_Complex8*) sdp_mem_data(out),
                    VML_LA
            );
        }
    }
    else if (sg_type == SDP_MEM_COMPLEX_DOUBLE)
    {
        for (int i = 0; i < repeats; i++)
        {
            vmzMul(
                    size * size,
                    (const MKL_Complex16*) sdp_mem_data_const(in1),
                    (const MKL_Complex16*) sdp_mem_data_const(in2),
                    (MKL_Complex16*) sdp_mem_data(out),
                    VML_LA
            );
        }
    }
    else
    {
        SDP_LOG_CRITICAL("Unsupported MKL number format");
        exit(1);
    }

    sdp_mem_free(out);
    sdp_mem_free(in1);
    sdp_mem_free(in2);
}
#endif


void test_accum_array_manual(
        int size,
        sdp_MemType sg_type,
        sdp_MemType data_type,
        sdp_MemType pattern_type,
        int repeats
)
{
    int64_t shape[2] = {size, size};
    sdp_Error status = SDP_SUCCESS;

    // Create subgrid
    sdp_Mem* out = sdp_mem_create(sg_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_Mem* in1 = sdp_mem_create(data_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_Mem* in2 = sdp_mem_create(pattern_type, SDP_MEM_CPU, 2, shape, &status);
    sdp_mem_set_value(out, 1, &status);
    sdp_mem_set_value(in1, 1, &status);
    sdp_mem_set_value(in2, -1, &status);
    if (status) exit(1);

    if (sg_type == SDP_MEM_COMPLEX_FLOAT)
    {
        for (int i = 0; i < repeats; i++)
        {
            const std::complex<float>* _in1 =
                    (const std::complex<float>*)sdp_mem_data_const(in1);
            const std::complex<float>* _in2 =
                    (const std::complex<float>*)sdp_mem_data_const(in2);
            std::complex<float>* _out = (std::complex<float>*)sdp_mem_data(
                    out
            );

            _Pragma("GCC ivdep")
            _Pragma("GCC unroll 8")
            for (int j = 0; j < size * size; j++, _in1++, _in2++, _out++)
            {
                *_out += *_in1 * *_in2;
            }
        }
    }
    else if (sg_type == SDP_MEM_COMPLEX_DOUBLE)
    {
        for (int i = 0; i < repeats; i++)
        {
            const std::complex<double>* _in1 =
                    (const std::complex<double>*)sdp_mem_data_const(in1);
            const std::complex<double>* _in2 =
                    (const std::complex<double>*)sdp_mem_data_const(in2);
            std::complex<double>* _out =
                    (std::complex<double>*)sdp_mem_data(out);
            _Pragma("GCC ivdep")
            _Pragma("GCC unroll 8")
            for (int j = 0; j < size * size; j++, _in1++, _in2++, _out++)
            {
                *_out += *_in1 * *_in2;
            }
        }
    }
    else
    {
        SDP_LOG_CRITICAL("Unsupported MKL number format");
        exit(1);
    }

    sdp_mem_free(out);
    sdp_mem_free(in1);
    sdp_mem_free(in2);
}


int main(int argc, const char* argv[])
{
    int repeats = 1;
    if (argc > 1)
    {
        repeats = std::atoi(argv[1]);
    }

    SDP_TMR_CREATE("test_accum_array", SDP_TIMER_NATIVE, 1);

    sdp_MemType sg_type = SDP_MEM_COMPLEX_DOUBLE;
    sdp_MemType data_type = SDP_MEM_COMPLEX_DOUBLE;
    sdp_MemType pattern_type = SDP_MEM_COMPLEX_DOUBLE;

    for (int size = 256; size <= 1024; size *= 2)
    {
        std::string size_name = "size=" + std::to_string(size);
        SDP_TMR_PUSH(size_name.c_str());
        const int exponents[] = { 0, -1, 1, -2, 2, 100, -100 };
        for (size_t i = 0; i < sizeof(exponents) / sizeof(int); i++)
        {
            int exponent = exponents[i];

            std::string exp_name = "exp=" + std::to_string(exponent);
            SDP_TMR_PUSH(exp_name.c_str());
            test_accum_array(size,
                    exponent,
                    false,
                    true,
                    sg_type,
                    data_type,
                    pattern_type,
                    repeats
            );
            SDP_TMR_POP;

            exp_name = "exp=" + std::to_string(exponent) + " [accum]";
            SDP_TMR_PUSH(exp_name.c_str());
            test_accum_array(size,
                    exponent,
                    true,
                    true,
                    sg_type,
                    data_type,
                    pattern_type,
                    repeats
            );
            SDP_TMR_POP;

            // For negative exponents, it makes a difference whether
            // we assume abs(in2)=1 or not
            if (exponent < 0)
            {
                exp_name = "exp=" + std::to_string(exponent) +
                        " [abs!=1]";
                SDP_TMR_PUSH(exp_name.c_str());
                test_accum_array(size,
                        exponent,
                        false,
                        false,
                        sg_type,
                        data_type,
                        pattern_type,
                        repeats
                );
                SDP_TMR_POP;

                exp_name = "exp=" + std::to_string(exponent) +
                        " [accum,abs!=1]";
                SDP_TMR_PUSH(exp_name.c_str());
                test_accum_array(size,
                        exponent,
                        true,
                        false,
                        sg_type,
                        data_type,
                        pattern_type,
                        repeats
                );
                SDP_TMR_POP;
            }

            if (exponent == 1)
            {
#ifdef SDP_HAVE_MKL
                SDP_TMR_PUSH("exp=1 [mkl]");
                test_accum_array_mkl(size,
                        sg_type,
                        data_type,
                        pattern_type,
                        repeats
                );
                SDP_TMR_POP;
#endif
                SDP_TMR_PUSH("exp=1 [manual]");
                test_accum_array_manual(size,
                        sg_type,
                        data_type,
                        pattern_type,
                        repeats
                );
                SDP_TMR_POP;
            }
        }
        SDP_TMR_POP;
    }
    SDP_TMR_REPORT;
    SDP_TMR_FREE;

    return 0;
}
