// Opt-in AVX-512F/DQ kernel. Build with -ffp-contract=off to preserve the
// order of operations in the scalar kinematic_wave constant term.
#include <float.h>
#include <immintrin.h>
#include <stdint.h>

// Compile the availability check for baseline x86, without global AVX flags.
int wave_batch_supported(void) {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq");
}

#define WAVE_TARGET __attribute__((target("avx512f,avx512dq")))
typedef __m512d Vec;
#define splat(x) _mm512_set1_pd(x)
#define gt(x, y) _mm512_cmp_pd_mask(x, y, _CMP_GT_OQ)
#define ge(x, y) _mm512_cmp_pd_mask(x, y, _CMP_GE_OQ)
#define eq(x, y) _mm512_cmp_pd_mask(x, y, _CMP_EQ_OQ)

// Approximate x^power by scaling the biased IEEE-754 exponent and fraction.
// Only used for a positive normal starting value, never as the final solution.
WAVE_TARGET static inline Vec seed(Vec x, double power) {
    const __m512i bias = _mm512_set1_epi64(0x3ff0000000000000LL);
    __m512i bits = _mm512_sub_epi64(_mm512_castpd_si512(x), bias);
    Vec scaled = _mm512_cvtepi64_pd(bits) * splat(power);
    return _mm512_castsi512_pd(_mm512_add_epi64(bias, _mm512_cvttpd_epi64(scaled)));
}

// Julia Float64[32,8] columns: q_in, q_prev, q_lat, alpha, dx, u_prev,
// discharge, flow area. Bit i (zero-based) requests a scalar replay of row i.
// Tail lanes are neither read nor written. Dry cells keep zero outputs.
// For fixed steps the caller appends steps columns of inflow and steps
// columns of output. Reuse the accepted fifth root between substeps. This
// saves a pow per step at the cost of roundoff relative to recomputing it.
WAVE_TARGET static inline uint32_t solve(double *data, int n, double dt, int steps) {
    if (n < 1 || n > 32) return UINT32_MAX;
    const Vec zero = splat(0.0), one = splat(1.0), time = splat(dt);
    uint32_t fallback = 0;
    for (int i = 0; i < n; i += 8) {
        const __mmask8 lanes = n - i >= 8 ? 0xff : (1u << (n - i)) - 1u;
        double *row = data + i;
        Vec prev = _mm512_maskz_loadu_pd(lanes, row + 32);
        const Vec lat = _mm512_maskz_loadu_pd(lanes, row + 64);
        const Vec a = _mm512_maskz_loadu_pd(lanes, row + 96);
        const Vec dx = _mm512_maskz_loadu_pd(lanes, row + 128);
        Vec up = _mm512_maskz_loadu_pd(lanes, row + 160);
        Vec q, area;
        for (int k = 0; k < steps; ++k) {
            const Vec in = _mm512_maskz_loadu_pd(lanes, steps == 1 ? row : row + 32*(8+k));
            const __mmask8 valid = ge(in, zero) & ge(prev, zero);
            const __mmask8 wet = lanes & valid & ~eq(in + prev + lat, zero);
            __mmask8 pending = wet | (lanes & ~valid);
            const Vec old_root = up;
            q = area = up = zero;

            if (wet) {
                const Vec d = _mm512_maskz_div_pd(wet & gt(dx, zero), time, dx);
                const Vec c = d * in + a * old_root * old_root * old_root + time * lat;
                __mmask8 active = wet & gt(c, splat(1e-12)) & gt(splat(1e40), c)
                    & gt(d, splat(1e-50)) & gt(splat(1e50), d)
                    & gt(a, splat(1e-50)) & gt(splat(1e50), a)
                    & gt(time, zero);
                Vec u = _mm512_min_pd(
                    seed(_mm512_mask_div_pd(one, active, c, d), 0.2),
                    seed(_mm512_mask_div_pd(one, active, c, a), 1.0 / 3.0));

                // Halley iterations on d*u^5 + a*u^3 = c. Freeze each converged
                // lane independently. Scalar Newton uses a different stopping rule.
                for (int j = 0; j < 5 && active; ++j) {
                    Vec u2 = u * u, u3 = u2 * u, flow = u3 * u * u;
                    Vec p = d * flow, t = a * u3, f = p + t - c;
                    __mmask8 ok = active & ge(flow, splat(1e-30))
                        & ge(splat(8.0 * DBL_EPSILON) * c, _mm512_abs_pd(f));
                    q = _mm512_mask_mov_pd(q, ok, flow);
                    area = _mm512_mask_mov_pd(area, ok, t);
                    up = _mm512_mask_mov_pd(up, ok, u);
                    pending &= ~ok;
                    active &= ~ok;
                    if (!active) break;
                    Vec h = splat(5.0) * p + splat(3.0) * t;
                    Vec den = h * h - f * (splat(10.0) * p + splat(3.0) * t);
                    u *= one - _mm512_maskz_div_pd(active, f * h, den);
                }
            }
            fallback |= (uint32_t)pending << i;
            if (steps > 1) _mm512_mask_storeu_pd(row + 32*(8+steps+k), lanes, q);
            prev = q;
        }
        _mm512_mask_storeu_pd(row + 192, lanes, q);
        _mm512_mask_storeu_pd(row + 224, lanes, area);
    }
    return fallback;
}

WAVE_TARGET uint32_t wave_batch(double *data, int n, double dt) {
    return solve(data, n, dt, 1);
}

WAVE_TARGET uint32_t wave_chain(double *data, int n, double dt, int steps) {
    if (steps < 2 || steps > 64) return UINT32_MAX;
    return solve(data, n, dt, steps);
}
