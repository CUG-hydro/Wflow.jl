// Optional Linux x86-64 kernel for analytical_layer_flow, glibc >= 2.35.
// gcc -O3 -fPIC -shared -ffp-contract=off drainage_avx512.c -lmvec -lm -Wl,-z,defs -o drainage.so
// Set WFLOW_DRAINAGE_LIB to the absolute path of the built library.
#include <immintrin.h>
#include <stdint.h>
#include <float.h>

typedef __m512d D;
extern D _ZGVeN8v_exp(D);
extern D _ZGVeN8v_log(D);
extern D _ZGVeN8v_log1p(D);
extern D _ZGVeN8v_expm1(D);

#define LOAD(x) _mm512_maskz_loadu_pd(valid, (x) + i)
#define COL(x) _mm512_mask_i64gather_pd(zero, active, offset, (x) + l, 8)
#define GATHER(x) _mm512_mask_i64gather_pd(zero, active, cells, (x), 8)
#define GT(x,y) _mm512_cmp_pd_mask(x, y, _CMP_GT_OQ)

__attribute__((target("avx512f,avx512dq"), noinline))
static void drain(int64_t n, double dt, double *water, double *transfer,
                  const double *thick, const int64_t *nl, const double *rain,
                  const double *ts, const double *tr, const double *c,
                  const double *frac, const double *kv0, const double *f) {
    const D zero = _mm512_setzero_pd(), one = _mm512_set1_pd(1.);
    const D seconds = _mm512_set1_pd(dt);
    const __m512i lanes = _mm512_set_epi64(7,6,5,4,3,2,1,0);
    // Compact only column indices, leaving state arrays in their original
    // layout. Lanes of equal depth finish together, so a single deep cell
    // no longer forces expensive vector transcendental calls in shallow lanes.
    enum { BLOCK = 512 };
    int64_t by_depth[4][BLOCK];
    for (int64_t start=0; start<n; start+=BLOCK) {
        int64_t end = start+BLOCK < n ? start+BLOCK : n;
        int used[4] = {0};
        for (int64_t i=start; i<end; i+=8) {
            __mmask8 valid = end-i >= 8 ? 255 : (__mmask8)((1u << (end-i))-1);
            __m512i count = _mm512_maskz_loadu_epi64(valid, nl+i);
            __m512i at = _mm512_add_epi64(lanes, _mm512_set1_epi64(i));
            __mmask8 dry = _mm512_cmpeq_epi64_mask(count, _mm512_setzero_si512());
            _mm512_mask_storeu_pd(transfer+i, valid & dry, zero);
            for (int d=0; d<4; ++d) {
                __mmask8 match = _mm512_cmpeq_epi64_mask(count, _mm512_set1_epi64(d+1));
                _mm512_mask_compressstoreu_epi64(by_depth[d]+used[d], match, at);
                used[d] += __builtin_popcount(match);
            }
        }
        for (int depth=0; depth<4; ++depth) {
            for (int j=0; j<used[depth]; j+=8) {
                __mmask8 active = used[depth]-j >= 8 ? 255 : (__mmask8)((1u << (used[depth]-j))-1);
                __m512i cells = _mm512_maskz_loadu_epi64(active, by_depth[depth]+j);
                __m512i offset = _mm512_slli_epi64(cells,2);
                D theta = GATHER(ts)-GATHER(tr), factor = GATHER(kv0), decay = zero-GATHER(f);
                D z = zero, flux = zero, precip = GATHER(rain);
                for (int l = 0; l <= depth; l++) {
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
                    _mm512_mask_i64scatter_pd(water+l, active, offset, next, 8);
                }
                _mm512_mask_i64scatter_pd(transfer, active, cells, flux, 8);
            }
        }
    }
}

// Test all fields in contiguous pairs of four-layer columns. Inactive
// layers often contain NaN and must not participate in the validity test.
__attribute__((target("avx512f,avx512dq"), noinline))
static int valid_columns(int64_t n, const double *water, const double *thick,
                         const int64_t *nl, const double *rain, const double *ts,
                         const double *tr, const double *c, const double *frac,
                         const double *kv0, const double *f) {
    const D zero = _mm512_setzero_pd(), one = _mm512_set1_pd(1.);
    const D largest = _mm512_set1_pd(DBL_MAX);
    for (int64_t i=0; i<n; i+=8) {
        __mmask8 valid = n-i >= 8 ? 255 : (__mmask8)((1u << (n-i))-1);
        __m512i count = _mm512_maskz_loadu_epi64(valid, nl+i);
        if (_mm512_cmpgt_epu64_mask(count, _mm512_set1_epi64(4))) return 0;
        __mmask8 ok = GT(LOAD(ts), LOAD(tr))
            & _mm512_cmp_pd_mask(_mm512_abs_pd(LOAD(rain)), largest, _CMP_LE_OQ)
            & _mm512_cmp_pd_mask(LOAD(kv0), zero, _CMP_GE_OQ)
            & _mm512_cmp_pd_mask(LOAD(f), zero, _CMP_GE_OQ);
        if ((ok & valid) != valid) return 0;
        for (int j=0; j<8 && i+j<n; j+=2) {
            int64_t k=4*(i+j);
            __mmask8 active = (__mmask8)((1u << nl[i+j]) - 1);
            if (i+j+1<n) active |= (__mmask8)(((1u << nl[i+j+1])-1)<<4);
            ok = GT(_mm512_maskz_loadu_pd(active, thick+k), zero)
                & GT(_mm512_maskz_loadu_pd(active, c+k), one)
                & _mm512_cmp_pd_mask(_mm512_maskz_loadu_pd(active, frac+k), zero, _CMP_GE_OQ)
                & _mm512_cmp_pd_mask(_mm512_abs_pd(_mm512_maskz_loadu_pd(active,water+k)), largest, _CMP_LE_OQ);
            if ((ok & active) != active) return 0;
        }
    }
    return 1;
}

// Decline unsupported columns before mutating any storage.
int wflow_drainage_v1(int64_t n, double dt, double *water, double *transfer,
                      const double *thick, const int64_t *nl, const double *rain,
                      const double *ts, const double *tr, const double *c,
                      const double *frac, const double *kv0, const double *f) {
    if (!__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512dq"))
        return 0;
    if (!valid_columns(n, water, thick, nl, rain, ts, tr, c, frac, kv0, f)) return 0;
    drain(n, dt, water, transfer, thick, nl, rain, ts, tr, c, frac, kv0, f);
    return 1;
}
