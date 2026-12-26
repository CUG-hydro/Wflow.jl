// Opt-in AVX-512F/DQ kernel. Build with -ffp-contract=off to preserve the
// order of operations in the scalar kinematic_wave constant term.
#include <float.h>
#include <immintrin.h>
#include <stdint.h>
#include <string.h>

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

// One Halley iteration shared by the fixed-step and diagonal kernels.
// Preserve accepted values independently as other lanes keep iterating.
WAVE_TARGET static inline __attribute__((always_inline)) __mmask8
chain_step(Vec *u, Vec a, Vec d, Vec c, Vec *q, Vec *area, Vec *up, __mmask8 active) {
    Vec x = *u, x3 = x*x*x, flow = x3*x*x;
    Vec p = d*flow, v = a*x3, f = p+v-c;
    __mmask8 ok = active & ge(flow, splat(1e-30))
        & ge(splat(8.0 * DBL_EPSILON)*c, _mm512_abs_pd(f));
    *q = _mm512_mask_mov_pd(*q, ok, flow);
    *area = _mm512_mask_mov_pd(*area, ok, v);
    *up = _mm512_mask_mov_pd(*up, ok, x);
    active &= ~ok;
    if (active) {
        Vec h = splat(5.0)*p + splat(3.0)*v;
        Vec den = h*h - f*(splat(10.0)*p + splat(3.0)*v);
        *u *= splat(1.0) - _mm512_maskz_div_pd(active, f*h, den);
    }
    return active;
}

// Advance independent eight-lane vectors together so divide latency in one
// Halley solve can overlap the others. The group count is a compile-time
// constant to keep the inner loops unrolled.
WAVE_TARGET static inline __attribute__((always_inline)) uint32_t
chain_groups(double *data, int n, double dt, int steps, int groups) {
    Vec q[4], up[4], a[4], d[4], lat[4], u[4], c[4], area[4], limit[4];
    __mmask8 lanes[4], allowed[4], active[4], pending[4];
    const Vec zero = splat(0.0), one = splat(1.0), time = splat(dt);
    uint32_t fallback = 0;
    for (int g = 0; g < groups; ++g) {
        const int count = n - 8*g;
        lanes[g] = count >= 8 ? 0xff : (1u << count) - 1u;
        double *row = data + 8*g;
        q[g] = _mm512_maskz_loadu_pd(lanes[g], row + 32);
        lat[g] = _mm512_maskz_loadu_pd(lanes[g], row + 64);
        a[g] = _mm512_maskz_loadu_pd(lanes[g], row + 96);
        Vec dx = _mm512_maskz_loadu_pd(lanes[g], row + 128);
        up[g] = _mm512_maskz_loadu_pd(lanes[g], row + 160);
        d[g] = _mm512_maskz_div_pd(gt(dx, zero), time, dx);
        allowed[g] = lanes[g] & gt(d[g], splat(1e-50)) & gt(splat(1e50), d[g])
            & gt(a[g], splat(1e-50)) & gt(splat(1e50), a[g]) & gt(time, zero);
        // Seed compares powers in L(x) = exponent + fractional mantissa.
        // For normal x, 0 <= log2(x) - L(x) < 0.087. At c < 0.75*a*(a/d)^1.5
        // the log2 gap log2((c/d)^0.2 / (c/a)^(1/3)) exceeds 0.055,
        // comfortably above 0.087/5 and floating-point rounding errors.
        // The cube-root seed therefore wins exactly throughout this range.
        Vec r = _mm512_maskz_div_pd(allowed[g], a[g], d[g]);
        limit[g] = splat(0.75) * a[g] * r * _mm512_sqrt_pd(r);
    }
    for (int k = 0; k < steps; ++k) {
        int any = 0;
        for (int g = 0; g < groups; ++g) {
            Vec in = _mm512_maskz_loadu_pd(lanes[g], data + 8*g + 32*(8+k));
            __mmask8 valid = ge(in, zero) & ge(q[g], zero);
            __mmask8 wet = lanes[g] & valid & ~eq(in + q[g] + lat[g], zero);
            pending[g] = wet | (lanes[g] & ~valid);
            c[g] = d[g]*in + a[g]*up[g]*up[g]*up[g] + time*lat[g];
            active[g] = wet & allowed[g] & gt(c[g], splat(1e-12)) & gt(splat(1e40), c[g]);
            pending[g] &= ~active[g];
            any |= active[g];
            q[g] = area[g] = up[g] = zero;
        }
        if (any) {
            for (int g = 0; g < groups; ++g) {
                if (!active[g]) continue;
                Vec v = seed(_mm512_mask_div_pd(one, active[g], c[g], a[g]), 1.0 / 3.0);
                if (active[g] & ge(c[g], limit[g])) {
                    Vec w = seed(_mm512_mask_div_pd(one, active[g], c[g], d[g]), 0.2);
                    v = _mm512_min_pd(w, v);
                }
                u[g] = v;
            }
            for (int j = 0; j < 5 && any; ++j) {
                any = 0;
                for (int g = 0; g < groups; ++g) {
                    if (!active[g]) continue;
                    active[g] = chain_step(&u[g], a[g], d[g], c[g], &q[g], &area[g],
                                           &up[g], active[g]);
                    any |= active[g];
                }
            }
        }
        for (int g = 0; g < groups; ++g) {
            fallback |= (uint32_t)(pending[g] | active[g]) << (8*g);
            _mm512_mask_storeu_pd(data + 8*g + 32*(8+steps+k), lanes[g], q[g]);
        }
    }
    for (int g = 0; g < groups; ++g) {
        _mm512_mask_storeu_pd(data + 8*g + 192, lanes[g], q[g]);
        _mm512_mask_storeu_pd(data + 8*g + 224, lanes[g], area[g]);
    }
    return fallback;
}

// Entirely dry full batches need only zeros in their output columns.
// A bitwise check conservatively sends negative zero through the normal path.
WAVE_TARGET static inline int all_zero(const double *data, int columns) {
    Vec bits = splat(0.0);
    for (int k = 0; k < columns; ++k) {
        const double *p = data + 32*k;
        bits = _mm512_or_pd(bits, _mm512_or_pd(
            _mm512_or_pd(_mm512_loadu_pd(p), _mm512_loadu_pd(p+8)),
            _mm512_or_pd(_mm512_loadu_pd(p+16), _mm512_loadu_pd(p+24))));
    }
    __m512i raw = _mm512_castpd_si512(bits);
    return !_mm512_test_epi64_mask(raw, raw);
}

// A single outlet has no other lanes to amortize the cost of a vector divide.
// Preserve the SIMD seed, expression order, convergence test and retry mask.
static inline double scalar_seed(double x, double power) {
    const int64_t bias = INT64_C(0x3ff0000000000000);
    int64_t bits;
    memcpy(&bits, &x, sizeof bits);
    bits = bias + (int64_t)((double)(bits - bias) * power);
    memcpy(&x, &bits, sizeof bits);
    return x;
}

static inline uint32_t chain_one(double *data, double dt, int steps) {
    double q = data[32], up = data[160], area;
    const double lat = data[64], a = data[96], dx = data[128];
    const double d = dx > 0.0 ? dt / dx : 0.0;
    const int allowed = d > 1e-50 && d < 1e50 && a > 1e-50 && a < 1e50 && dt > 0.0;
    uint32_t fallback = 0;
    for (int k = 0; k < steps; ++k) {
        const double in = data[32*(8+k)], prev = q, root = up;
        q = area = up = 0.0;
        if (!(in >= 0.0 && prev >= 0.0)) {
            fallback = 1;
        } else if (in + prev + lat != 0.0) {
            const double c = d * in + a * root * root * root + dt * lat;
            if (allowed && c > 1e-12 && c < 1e40) {
                const double y = scalar_seed(c / d, 0.2), z = scalar_seed(c / a, 1.0 / 3.0);
                double x = y < z ? y : z;
                for (int j = 0; j < 5; ++j) {
                    double x3 = x * x * x, flow = x3 * x * x;
                    double p = d * flow, t = a * x3, f = p + t - c;
                    if (flow >= 1e-30 && __builtin_fabs(f) <= 8.0 * DBL_EPSILON * c) {
                        q = flow;
                        area = t;
                        up = x;
                        break;
                    }
                    double h = 5.0 * p + 3.0 * t;
                    double den = h * h - f * (10.0 * p + 3.0 * t);
                    x *= 1.0 - f * h / den;
                }
            }
            if (q == 0.0) fallback = 1;
        }
        data[32*(8+steps+k)] = q;
    }
    data[192] = q;
    data[224] = area;
    return fallback;
}

WAVE_TARGET uint32_t wave_chain(double *data, int n, double dt, int steps) {
    if (steps < 2 || steps > 64 || n < 1 || n > 32) return UINT32_MAX;
    if (n == 1) return chain_one(data, dt, steps);
    if (n <= 8) return chain_groups(data, n, dt, steps, 1);
    if (n <= 16) return chain_groups(data, n, dt, steps, 2);
    if (n <= 24) return chain_groups(data, n, dt, steps, 3);
    if (n == 32 && all_zero(data + 32, 2) && all_zero(data + 256, steps)) {
        memset(data + 192, 0, 64 * sizeof(double));
        memset(data + 32*(8+steps), 0, 32 * steps * sizeof(double));
        return 0;
    }
    return chain_groups(data, n, dt, steps, 4);
}

// Advance one diagonal of the graph x time grid. The rows for a diagonal
// are contiguous in level order. A reach at level L computes step t-L,
// so its upstream histories through that step were completed earlier.
WAVE_TARGET static inline __attribute__((always_inline)) int
front_rows(double *data, const int64_t *topo, double *history, int64_t n, int sources,
           int steps, int t, double dt, int count, int groups) {
    const Vec zero = splat(0.0), one = splat(1.0), time = splat(dt);
    Vec a[4], d[4], c[4], u[4], q[4], area[4], up[4];
    __mmask8 lanes[4], active[4];
    __m512i dest[4];
    int any = 0;
    for (int g = 0; g < groups; ++g) {
        const int left = count - 8*g;
        lanes[g] = left >= 8 ? 0xff : (1u << left) - 1u;
        double *row = data + 8*g;
        const int64_t *map = topo + 8*g;
        const __m512i step = _mm512_sub_epi64(_mm512_set1_epi64(t),
            _mm512_maskz_loadu_epi64(lanes[g], map));
        const __m512i stride = _mm512_set1_epi64(steps);
        dest[g] = _mm512_add_epi64(step, _mm512_mullo_epi64(stride,
            _mm512_maskz_loadu_epi64(lanes[g], map+n)));
        Vec in = zero;
        for (int s = 0; s < sources; ++s) {
            __m512i src = _mm512_maskz_loadu_epi64(lanes[g], map+(2+s)*n);
            __mmask8 present = lanes[g] & _mm512_cmpge_epi64_mask(src, _mm512_setzero_si512());
            if (!present) break;
            __m512i offset = _mm512_add_epi64(step, _mm512_mullo_epi64(stride, src));
            in += _mm512_mask_i64gather_pd(zero, present, offset, history, 8);
        }
        Vec prev = _mm512_maskz_loadu_pd(lanes[g], row);
        Vec lat = _mm512_maskz_loadu_pd(lanes[g], row+n);
        a[g] = _mm512_maskz_loadu_pd(lanes[g], row+2*n);
        d[g] = _mm512_maskz_loadu_pd(lanes[g], row+3*n);
        Vec root = _mm512_maskz_loadu_pd(lanes[g], row+4*n);
        if (lanes[g] & ~(ge(in, zero) & ge(prev, zero))) return 1;
        active[g] = lanes[g] & ~eq(in + prev + lat, zero);
        c[g] = d[g]*in + a[g]*root*root*root + time*lat;
        if (active[g] & ~(gt(c[g], splat(1e-12)) & gt(splat(1e40), c[g])
                & gt(d[g], splat(1e-50)) & gt(splat(1e50), d[g])
                & gt(a[g], splat(1e-50)) & gt(splat(1e50), a[g]))) return 1;
        Vec total = _mm512_maskz_loadu_pd(lanes[g], row+6*n);
        _mm512_mask_storeu_pd(row+6*n, lanes[g], total+in*time);
        _mm512_mask_storeu_pd(row+7*n, lanes[g], in);
        q[g] = area[g] = up[g] = zero;
        u[g] = _mm512_min_pd(
            seed(_mm512_mask_div_pd(one, active[g], c[g], d[g]), 0.2),
            seed(_mm512_mask_div_pd(one, active[g], c[g], a[g]), 1.0 / 3.0));
        any |= active[g];
    }
    for (int j = 0; j < 5 && any; ++j) {
        any = 0;
        for (int g = 0; g < groups; ++g) {
            if (!active[g]) continue;
            active[g] = chain_step(&u[g], a[g], d[g], c[g], &q[g], &area[g],
                                   &up[g], active[g]);
            any |= active[g];
        }
    }
    if (any) return 1;
    for (int g = 0; g < groups; ++g) {
        double *row = data + 8*g;
        _mm512_mask_i64scatter_pd(history, lanes[g], dest[g], q[g], 8);
        _mm512_mask_storeu_pd(row, lanes[g], q[g]);
        _mm512_mask_storeu_pd(row+4*n, lanes[g], up[g]);
        _mm512_mask_storeu_pd(row+5*n, lanes[g], area[g]);
        Vec total = _mm512_maskz_loadu_pd(lanes[g], row+8*n);
        _mm512_mask_storeu_pd(row+8*n, lanes[g], total+q[g]*time);
    }
    return 0;
}

// The caller provides a reservoir-free segment and scratch state. Packed
// columns hold q, qlat, alpha, dt/dx, fifth root, area, integrated inflow,
// last inflow and integrated discharge. Topology columns are level, node
// and upstream nodes (zero-based with -1 padding). History is indexed by
// node * steps + step, including already completed upstream segments. If any
// substep needs scalar replay, discard the entire segment and retry by level.
WAVE_TARGET int wave_front(double *data, const int64_t *offsets, const int64_t *topo,
                          double *history, int levels, int sources, int steps, double dt) {
    if (levels < 1 || steps < 2 || steps > 64 || !(dt > 0.0)) return 1;
    const int64_t n = offsets[levels];
    for (int t = 0; t < levels+steps-1; ++t) {
        const int lo = t+1 > steps ? t+1-steps : 0;
        const int hi = t+1 < levels ? t+1 : levels;
        for (int64_t i = offsets[lo]; i < offsets[hi]; i += 32) {
            int count = offsets[hi]-i < 32 ? offsets[hi]-i : 32;
            int failed;
            if (count <= 8)
                failed = front_rows(data+i, topo+i, history, n, sources, steps, t, dt, count, 1);
            else if (count <= 16)
                failed = front_rows(data+i, topo+i, history, n, sources, steps, t, dt, count, 2);
            else if (count <= 24)
                failed = front_rows(data+i, topo+i, history, n, sources, steps, t, dt, count, 3);
            else
                failed = front_rows(data+i, topo+i, history, n, sources, steps, t, dt, count, 4);
            if (failed) return 1;
        }
    }
    return 0;
}
