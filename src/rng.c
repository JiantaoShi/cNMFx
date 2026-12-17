/* Reproduces numpy.random.RandomState(seed) so that replicate seeds and random
   starts are the same as in the Python implementation of cNMF. */
#include <math.h>
#include "cnmfx.h"

void np_seed(np_rng *r, uint32_t seed) {
    for (int i = 0; i < 624; i++) {
        r->key[i] = seed;
        seed = 1812433253U * (seed ^ (seed >> 30)) + (uint32_t)i + 1U;
    }
    r->pos = 624;
    r->has_gauss = 0;
    r->gauss = 0.0;
}

static void np_refill(np_rng *r) {
    uint32_t *mt = r->key;
    for (int i = 0; i < 624; i++) {
        uint32_t y = (mt[i] & 0x80000000U) | (mt[(i + 1) % 624] & 0x7fffffffU);
        mt[i] = mt[(i + 397) % 624] ^ (y >> 1) ^ ((y & 1U) ? 0x9908b0dfU : 0U);
    }
    r->pos = 0;
}

uint32_t np_u32(np_rng *r) {
    if (r->pos == 624) np_refill(r);
    uint32_t y = r->key[r->pos++];
    y ^= y >> 11;
    y ^= (y << 7) & 0x9d2c5680U;
    y ^= (y << 15) & 0xefc60000U;
    y ^= y >> 18;
    return y;
}

double np_double(np_rng *r) {
    uint32_t a = np_u32(r) >> 5, b = np_u32(r) >> 6;
    return (a * 67108864.0 + b) / 9007199254740992.0;
}

double np_gauss(np_rng *r) {
    if (r->has_gauss) {
        r->has_gauss = 0;
        return r->gauss;
    }
    double x1, x2, r2;
    do {
        x1 = 2.0 * np_double(r) - 1.0;
        x2 = 2.0 * np_double(r) - 1.0;
        r2 = x1 * x1 + x2 * x2;
    } while (r2 >= 1.0 || r2 == 0.0);
    double f = sqrt(-2.0 * log(r2) / r2);
    r->gauss = f * x1;
    r->has_gauss = 1;
    return f * x2;
}

/* Uniform integer in [0, range], numpy's masked rejection method */
uint32_t np_bounded(np_rng *r, uint32_t range) {
    uint32_t mask = range, v;
    mask |= mask >> 1; mask |= mask >> 2; mask |= mask >> 4;
    mask |= mask >> 8; mask |= mask >> 16;
    do { v = np_u32(r) & mask; } while (v > range);
    return v;
}
