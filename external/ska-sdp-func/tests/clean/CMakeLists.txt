if (CUDAToolkit_FOUND)
    # Both tests contain GPU-only gridder code.
    SKA_SDP_FUNC_TEST(
        test_hogbom_clean
        test_ms_clean_cornwell
    )
endif()
