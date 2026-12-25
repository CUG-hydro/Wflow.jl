// Optional Linux x86-64 kernel for analytical_layer_flow, glibc >= 2.35.
// gcc -O3 -fPIC -shared -ffp-contract=off drainage_avx512.c -lmvec -lm -Wl,-z,defs -o drainage.so
// Set WFLOW_DRAINAGE_LIB to the absolute path of the built library.
#include <immintrin.h>
#include <stdint.h>
#include <math.h>

typedef __m512d D;
extern D _ZGVeN8v_exp(D);
extern D _ZGVeN8v_log(D);
extern D _ZGVeN8v_log1p(D);
extern D _ZGVeN8v_expm1(D);

#define LOAD(x) _mm512_maskz_loadu_pd(valid, (x) + i)
#define COL(x) _mm512_mask_i64gather_pd(zero, active, offset, (x) + 4*i + l, 8)
#define GT(x,y) _mm512_cmp_pd_mask(x, y, _CMP_GT_OQ)

__attribute__((target("avx512f,avx512dq"), noinline))
static void drain(int64_t n, double dt, double *water, double *transfer,
                  const double *thick, const int64_t *nl, const double *rain,
                  const double *ts, const double *tr, const double *c,
                  const double *frac, const double *kv0, const double *f) {
    const D zero = _mm512_setzero_pd(), one = _mm512_set1_pd(1.);
    const D seconds = _mm512_set1_pd(dt);
    const __m512i offset = _mm512_set_epi64(28,24,20,16,12,8,4,0);
    for (int64_t i = 0; i < n; i += 8) {
        __mmask8 valid = n-i >= 8 ? 255 : (1u << (n-i))-1;
        __m512i count = _mm512_maskz_loadu_epi64(valid, nl+i);
        D theta = LOAD(ts)-LOAD(tr), factor = LOAD(kv0), decay = zero-LOAD(f);
        D z = zero, flux = zero, precip = LOAD(rain);
        for (int l = 0; l < 4; l++) {
            __mmask8 active = _mm512_cmpgt_epi64_mask(count, _mm512_set1_epi64(l));
            if (!active) break;
            D dz = COL(thick);
            D u = _mm512_max_pd(zero, COL(water)+(l ? flux : precip)*seconds);
            z += dz;
            D cap = dz*theta;
            D kv = (COL(frac)*factor)*_ZGVeN8v_exp(decay*z);
            D available = kv*seconds;
            D excess = _mm512_max_pd(zero, u-cap);
            D initial = _mm512_min_pd(u, cap);
            __mmask8 wet = active & GT(u,zero) & GT(available,excess);
            D b = _mm512_mask_mov_pd(one, wet, COL(c)-one);
            D x = _mm512_mask_div_pd(one, wet, initial, cap);
            D a = _mm512_maskz_div_pd(wet, available-excess, cap);
            D scale = (b*a)*_ZGVeN8v_exp(b*_ZGVeN8v_log(x));
            D d = (zero-initial)*_ZGVeN8v_expm1((zero-_ZGVeN8v_log1p(scale))/b);
            D next = _mm512_mask_mov_pd(u-available, wet, initial-d);
            D rate = _mm512_mask_mov_pd(kv, wet, (excess+d)/seconds);
            next = _mm512_maskz_mov_pd(GT(u,zero), next);
            flux = _mm512_mask_mov_pd(flux, active, _mm512_maskz_mov_pd(GT(u,zero), rate));
            _mm512_mask_i64scatter_pd(water+4*i+l, active, offset, next, 8);
        }
        _mm512_mask_storeu_pd(transfer+i, valid, flux);
    }
}

// Decline unsupported columns before mutating any storage.
int wflow_drainage_v1(int64_t n, double dt, double *water, double *transfer,
                      const double *thick, const int64_t *nl, const double *rain,
                      const double *ts, const double *tr, const double *c,
                      const double *frac, const double *kv0, const double *f) {
    if (!__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512dq"))
        return 0;
    for (int64_t i = 0; i < n; ++i) {
        if (nl[i] < 0 || nl[i] > 4 || !(ts[i] > tr[i]) || !isfinite(rain[i]) ||
            !(kv0[i] >= 0.) || !(f[i] >= 0.)) return 0;
        for (int l = 0; l < nl[i]; ++l) {
            int64_t j = 4*i+l;
            if (!(thick[j] > 0.) || !(c[j] > 1.) || !(frac[j] >= 0.) ||
                !isfinite(water[j])) return 0;
        }
    }
    drain(n, dt, water, transfer, thick, nl, rain, ts, tr, c, frac, kv0, f);
    return 1;
}
