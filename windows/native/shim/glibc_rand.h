/*
 * The random numbers of glibc, for AUGUSTUS on Windows.
 *
 * AUGUSTUS estimates the probability of each exon and gene from random samples
 * and starts from srand(1), so its output depends on the C library. Windows has
 * another generator with only 32768 values. This one gives the numbers that
 * Linux gives (the additive feedback generator, r[i] = r[i-3] + r[i-31]).
 *
 * Included before every source file with -include.
 */
#pragma once
#include <cstdlib>
#include <algorithm>  // these two mention std::rand themselves
#include <stdlib.h>
#include <cstdint>
#undef RAND_MAX
#define RAND_MAX 2147483647

struct GlibcRand {
    uint32_t r[31];
    int i;
    explicit GlibcRand(unsigned seed) { start(seed); }
    void start(unsigned seed) {
	int32_t w = seed ? (int32_t) seed : 1;
	r[0] = (uint32_t) w;
	for (int k = 1; k < 31; k++) {
	    int64_t v = 16807LL * w % 2147483647;
	    w = (int32_t) (v < 0 ? v + 2147483647 : v);
	    r[k] = (uint32_t) w;
	}
	i = 3;
	for (int k = 0; k < 310; k++)
	    next();
    }
    int next() {
	// r[] is a ring of the last 31 values; r[i] is the oldest one.
	r[i] += r[(i + 28) % 31];
	uint32_t v = r[i];
	i = (i + 1) % 31;
	return (int) (v >> 1);
    }
    static GlibcRand &get() { static GlibcRand g(1); return g; }
};

inline int glibc_rand() { return GlibcRand::get().next(); }
inline void glibc_srand(unsigned seed) { GlibcRand::get().start(seed); }
#define rand glibc_rand
#define srand glibc_srand
