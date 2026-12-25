// Julia 1.11.7 base/special/{log,exp}.jl adapted for eight double lanes.
// MIT license, see Julia-LICENSE.txt. Keep -ffp-contract=off and explicit FMA.
#include <immintrin.h>
#include <stdint.h>
typedef __m512d D;
typedef __m512i I;
#define B _mm512_set1_pd
#define K _mm512_set1_epi64
#define fm _mm512_fmadd_pd
#define bits _mm512_castpd_si512
#define fp _mm512_castsi512_pd
#define gather(p,j) _mm512_i64gather_pd(j,p,8)
#define gt(x,y) _mm512_cmp_pd_mask(x,y,_CMP_GT_OQ)
static inline D power8(D x,D c,const double *t,int *bad){
    if(gt(x,B(0x1p-1022))!=255){*bad=1;return B(0);}
    D y=fp((bits(x)&K(0xfffffffffffff))|K(0x3ff0000000000000));
    D m=_mm512_cvtepi64_pd(_mm512_srli_epi64(bits(x),52)-K(1023));
    D F=(y+B(0x1p45))-B(0x1p45);
    I j=_mm512_cvttpd_epi64(F*B(128))-K(128);
    D hi=m*B(0.6931471805601177)+gather(t,j);
    D lo=m*B(-1.7239444525614835e-13)+gather(t+129,j);
    D u=B(2)*(y-F)/(y+F),v=u*u;
    D q=u*v*fm(v,B(0.012500053168098584),B(0.08333333333303913));
    D l=hi+(u+(q+lo));
    __mmask8 close=gt(x,B(0.9394130628134757))&gt(B(1.0644944589178595),x);
    if(close){
        D f=x-B(1),g=B(1)/(B(2)+f);
        u=B(2)*f*g;v=u*u;
        q=u*v*fm(v,fm(v,fm(v,B(0.0004348877777076146),B(0.0022321399879194482)),B(0.012500000003771751)),B(0.08333333333333179));
        l=_mm512_mask_mov_pd(l,close,u+fm(fm(-u,f,B(2)*(f-u)),g,q));
    }
    D a=l*c;
    if(gt(_mm512_abs_pd(a),B(708))){*bad=1;return B(0);}
    D z=fm(a,B(369.3299304675746),B(6.755399441055744e15));
    D n=z-B(6.755399441055744e15);
    D r=fm(n,B(-6.327543041662719e-14),fm(n,B(-0.002707606173999011),a));
    I ix=bits(z)&K(255);
    D h=gather(t+258,ix),b=gather(t+514,ix);
    D poly=r*fm(r,fm(r,fm(r,B(0.04166666857598777),B(0.1666666857598779)),B(0.4999999999999997)),B(0.9999999999999912));
    D s=fm(h,poly,b)+h;
    return fp(bits(s)+_mm512_slli_epi64(_mm512_srli_epi64(bits(z),8),52));
}
typedef struct {int64_t i,n;double u,f,rate,cap,c;} Store;
int available(void){return !!(__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq"));}
int solve(Store *a,int count,const double *table){
    int bad=0;
    I idx=_mm512_setr_epi64(0,7,14,21,28,35,42,49);
    for(int pos=0;pos+8<=count;pos+=8){
        Store *p=a+pos;
        I n=_mm512_i64gather_epi64(idx,&p->n,8);
        D u=gather(&p->u,idx),f=gather(&p->f,idx),rate=gather(&p->rate,idx),cap=gather(&p->cap,idx),c=gather(&p->c,idx);
        int end=_mm512_reduce_max_epi64(n);
        for(int k=0;k<end;++k){
            D w=power8(u/cap,c,table,&bad);
            if(bad) break;
            D take=_mm512_min_pd(u,rate*_mm512_min_pd(w,B(1)));
            __mmask8 active=_mm512_cmpgt_epi64_mask(n,K(k));
            u=_mm512_mask_sub_pd(u,active,u,take);
            f=_mm512_mask_add_pd(f,active,f,take);
        }
        if(bad){bad=0;continue;}
        _mm512_i64scatter_pd(&p->u,idx,u,8);
        _mm512_i64scatter_pd(&p->f,idx,f,8);
        _mm512_i64scatter_epi64(&p->n,idx,K(0),8);
    }
    return 0;
}
