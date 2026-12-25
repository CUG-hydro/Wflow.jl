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
static inline __attribute__((always_inline)) D power8(D x,D c,const double *t,int *bad,int near){
    *bad |= (gt(x,B(0x1p-1022))!=255);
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
    if(near){
        D f=x-B(1),g=B(1)/(B(2)+f);
        u=B(2)*f*g;v=u*u;
        q=u*v*fm(v,fm(v,fm(v,B(0.0004348877777076146),B(0.0022321399879194482)),B(0.012500000003771751)),B(0.08333333333333179));
        l=_mm512_mask_mov_pd(l,close,u+fm(fm(-u,f,B(2)*(f-u)),g,q));
    }
    D a=l*c;
    *bad |= (gt(_mm512_abs_pd(a),B(708))!=0);
    D z=fm(a,B(369.3299304675746),B(6.755399441055744e15));
    D n=z-B(6.755399441055744e15);
    D r=fm(n,B(-6.327543041662719e-14),fm(n,B(-0.002707606173999011),a));
    I ix=bits(z)&K(255);
    D h=gather(t+258,ix),b=gather(t+514,ix);
    D poly=r*fm(r,fm(r,fm(r,B(0.04166666857598777),B(0.1666666857598779)),B(0.4999999999999997)),B(0.9999999999999912));
    D s=fm(h,poly,b)+h;
    return fp(bits(s)+_mm512_slli_epi64(_mm512_srli_epi64(bits(z),8),52));
}

// Bit masks keep gather indices within [0,128] and [0,255] even on fallback.
// Delay writing state until the entire batch passes the numeric guards.
static inline __attribute__((always_inline)) int batch(double *p,const double *table,int groups){
    int bad=0;
    D u[4],f[4],cap[4],c[4],a[4];
    I n[4],mx=K(0);
    for(int l=0;l<groups;l++){
        double *r=p+56*l;
        n[l]=_mm512_loadu_si512(r+8);
        mx=_mm512_max_epi64(n[l],mx);
        u[l]=_mm512_loadu_pd(r+16);
        f[l]=_mm512_loadu_pd(r+24);
        a[l]=_mm512_loadu_pd(r+32);
        cap[l]=_mm512_loadu_pd(r+40);
        c[l]=_mm512_loadu_pd(r+48);
    }
    int end=_mm512_reduce_max_epi64(mx);
    // Storage can only decrease within the substep loop for nonnegative
    // rates. After all lanes leave the near-one interval, omit its polynomial.
    int k=0;
    for(;k<end;k++){
        int high=0;
        #pragma GCC unroll 4
        for(int l=0;l<groups;l++){
            D x=u[l]/cap[l];
            high |= gt(x,B(0.9394130628134757));
            D h=power8(x,c[l],table,&bad,1);
            D t=_mm512_min_pd(u[l],a[l]*_mm512_min_pd(h,B(1)));
            __mmask8 A=_mm512_cmpgt_epi64_mask(n[l],K(k));
            u[l]=_mm512_mask_sub_pd(u[l],A,u[l],t);
            f[l]=_mm512_mask_add_pd(f[l],A,f[l],t);
        }
        if(!high){k++;break;}
    }
    for(;k<end;k++){
        #pragma GCC unroll 4
        for(int l=0;l<groups;l++){
            D x=u[l]/cap[l];
            D h=power8(x,c[l],table,&bad,0);
            D t=_mm512_min_pd(u[l],a[l]*_mm512_min_pd(h,B(1)));
            __mmask8 A=_mm512_cmpgt_epi64_mask(n[l],K(k));
            u[l]=_mm512_mask_sub_pd(u[l],A,u[l],t);
            f[l]=_mm512_mask_add_pd(f[l],A,f[l],t);
        }
    }
    if(bad)return 1;
    for(int l=0;l<groups;l++){
        _mm512_storeu_pd(p+56*l+16,u[l]);
        _mm512_storeu_pd(p+56*l+24,f[l]);
    }
    return 0;
}
int pair6(double *p,const double *t){return batch(p,t,2);}
int quad6(double *p,const double *t){return batch(p,t,4);}
