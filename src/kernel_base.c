#include "platform.h"
#define VL 4
#define KFN(x) x##_base
#define KTARGET 
#include "kernel_impl.h"

const kernel_t kernel_base = {"base", VL, gram_base, iterate_base, dist2_base, mix_base};
