#include "platform.h"
#ifdef CNMFX_X86
#define VL 16
#define KFN(x) x##_avx512
#define KTARGET __attribute__((target("avx512f,avx2,fma")))
#include "kernel_impl.h"

const kernel_t kernel_avx512 = {"avx512", VL, gram_avx512, iterate_avx512, dist2_avx512, mix_avx512};
#else
typedef int cnmfx_avx512_unused;
#endif
