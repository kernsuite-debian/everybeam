// This checks if compiler options are set consistently. If not set
// consistently, the type of aocommon's MC2x2 and MC2x2F may differ between
// EveryBeam and the user software like Dp3 or WSClean, causing linking errors.
#include "config.h"
#if defined(USE_AVX_MATRIX) != COMPILED_WITH_AVX_MATRIX
#error Inconsistency in architecture or portability during compilation of EveryBeam. This is probably caused by compiling EveryBeam for a different architecture to what is being used now. Check that the same portability and/or target architecture settings are used for EveryBeam and all applications that use EveryBeam.
#endif
