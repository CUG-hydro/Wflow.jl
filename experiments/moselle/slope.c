// Same scalar operations as wave2.jl. Each lane freezes upon convergence.
// Return a mask for complete scalar replays on exceptional lanes.
#include <immintrin.h>
typedef __m512d D;
typedef __m512i I;
#define B _mm512_set1_pd
#define gt(x,y) _mm512_cmp_pd_mask(x,y,_CMP_GT_OQ)
#define ge(x,y) _mm512_cmp_pd_mask(x,y,_CMP_GE_OQ)
#define load(j) _mm512_loadu_pd(z+8*(j))
static inline D seed(D x,double m){
    I bias=_mm512_set1_epi64(0x3ff0000000000000);
    return _mm512_castsi512_pd(bias+_mm512_cvttpd_epi64(_mm512_cvtepi64_pd(_mm512_castpd_si512(x)-bias)*B(m)));
}
int chain(double *z, int count, double *out){
    D q=load(0),xp=load(1),d=load(2),a=load(3),lat=load(4),src=load(5);
    __mmask8 bad=~(gt(a,B(1e-50))&gt(d,B(1e-50))&gt(B(1e50),a)&gt(B(1e50),d));
    for(int k=0;k<count;k++){
        D in=load(6+k),c=(d*in+a*xp)+src;
        __mmask8 dry=_mm512_cmp_pd_mask(in+q+lat,B(0),_CMP_EQ_OQ);
        __mmask8 todo=~(dry|bad);
        q=xp=B(0);
        bad|=todo&~(gt(c,B(1e-40))&gt(B(1e40),c));
        todo&=~bad;
        if(todo){
            D x=_mm512_min_pd(seed(c/d,0.2),seed(c/a,1./3.));
            for(int j=0;j<5;j++){
                D xx=x*x,v=x*xx,u=v*xx,p=d*u,t=a*v,f=p+t-c;
                __mmask8 ok=todo&ge(B(1.8e-15)*c,_mm512_abs_pd(f))&ge(u,B(1.e-30));
                xp=_mm512_mask_mov_pd(xp,ok,v);
                q=_mm512_mask_mov_pd(q,ok,u);
                todo&=~ok;
                if(!todo)break;
                D h=B(5)*p+B(3)*t;
                x*=B(1)-f*h/(h*h-f*(B(10)*p+B(3)*t));
            }
            bad|=todo;
        }
        _mm512_storeu_pd(out+8*k,q);
    }
    _mm512_storeu_pd(out+8*count,xp);
    return bad;
}
