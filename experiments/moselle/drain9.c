// Four layers per cell in Julia SVector layout. One block call, no packing pass.
#include <immintrin.h>
#include <stdint.h>
typedef __m512d D;
extern D _ZGVeN8v_exp(D);
extern D _ZGVeN8v_log(D);
extern D _ZGVeN8v_log1p(D);
extern D _ZGVeN8v_expm1(D);
#define load(x) _mm512_maskz_loadu_pd(valid,(x)+i)
#define col(x) _mm512_mask_i64gather_pd(zero,active,offset,(x)+4*i+l,8)
#define gt(a,b) _mm512_cmp_pd_mask(a,b,_CMP_GT_OQ)
void drain9(int start,int end, double *water,double *transfer,const double *thick,
            const int64_t *nl,const double *rain,const double *ts,const double *tr,
            const double *c,const double *frac,const double *kv0,const double *f){
    const D zero=_mm512_setzero_pd(),one=_mm512_set1_pd(1.);
    const __m512i offset=_mm512_set_epi64(28,24,20,16,12,8,4,0);
    for(int i=start;i<end;i+=8){
        __mmask8 valid=end-i>=8?255:(1u<<(end-i))-1;
        __m512i count=_mm512_maskz_loadu_epi64(valid,nl+i);
        D theta=load(ts)-load(tr),factor=load(kv0),decay=zero-load(f);
        D z=zero,flux=zero,precip=load(rain);
        for(int l=0;l<4;l++){
            __mmask8 active=_mm512_cmpgt_epi64_mask(count,_mm512_set1_epi64(l));
            if(!active)break;
            D dz=col(thick),u=col(water)+(l?flux:precip);
            z+=dz;
            D cap=dz*theta;
            D kv=(col(frac)*factor)*_ZGVeN8v_exp(decay*z);
            D excess=_mm512_min_pd(kv,_mm512_max_pd(zero,u-cap));
            D s=_mm512_max_pd(zero,u-excess);
            __mmask8 wet=active & gt(s,zero) & gt(kv,excess);
            D b=_mm512_mask_mov_pd(one,wet,col(c)-one);
            D x=_mm512_mask_div_pd(one,wet,s,cap);
            D a=_mm512_maskz_div_pd(wet,kv,cap);
            D scale=(b*a)*_ZGVeN8v_exp(b*_ZGVeN8v_log(x));
            D d=(zero-s)*_ZGVeN8v_expm1((zero-_ZGVeN8v_log1p(scale))/b);
            D next=s-d;
            flux=_mm512_mask_mov_pd(flux,active,excess+d);
            _mm512_mask_i64scatter_pd(water+4*i+l,active,offset,next,8);
        }
        _mm512_mask_storeu_pd(transfer+i,valid,flux);
    }
}
