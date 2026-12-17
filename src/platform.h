#ifndef CNMFX_PLATFORM_H
#define CNMFX_PLATFORM_H
/* Run-time dispatch is used on x86-64 with GCC >= 6 or clang. It is switched
   off on Windows, where GCC does not keep AVX stack slots aligned. */
#if (defined(__x86_64__) && !defined(_WIN32)) && (defined(__clang__) || (defined(__GNUC__) && __GNUC__ >= 6))
#define CNMFX_X86 1
#endif
#endif
