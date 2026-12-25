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
#undef load
#define load(i,j) _mm512_loadu_pd(z+32*(j)+8*(i))
// Four independent eight-wide wave solves, one thread and unchanged per-lane math.
static inline __attribute__((always_inline)) unsigned fixed9(const double *z,int count,double *out,int n){
    D q[4],xp[4],a[4],d[4],lat[4],src[4],x[4],c[4];
    __mmask8 bad[4],todo[4];

    for(int l=0;l<n;l++){
        q[l]=load(l,0);xp[l]=load(l,1);d[l]=load(l,2);a[l]=load(l,3);
        lat[l]=load(l,4);src[l]=load(l,5);
        bad[l]=~(gt(a[l],B(1e-50))&gt(d[l],B(1e-50))&gt(B(1e50),a[l])&gt(B(1e50),d[l]));
    }
    for(int k=0;k<count;k++){
        int active9=0;
        for(int l=0;l<n;l++){
            D in=load(l,k+6);
            c[l]=(d[l]*in+a[l]*xp[l])+src[l];
            __mmask8 dry=_mm512_cmp_pd_mask(in+q[l]+lat[l],B(0),_CMP_EQ_OQ);
            todo[l]=~(dry|bad[l]);
            bad[l]|=todo[l]&~(gt(c[l],B(1e-40))&gt(B(1e40),c[l]));
            todo[l]&=~bad[l]; active9|=todo[l];
            q[l]=xp[l]=B(0);
            D den=_mm512_mask_mov_pd(B(1),todo[l],c[l]);
            x[l]=_mm512_min_pd(seed(den/_mm512_mask_mov_pd(B(1),todo[l],d[l]),0.2),
                               seed(den/_mm512_mask_mov_pd(B(1),todo[l],a[l]),1./3.));
        }
        if(active9) for(int j=0;j<5;j++){
            int any=0;
            for(int l=0;l<n;l++){
                D xx=x[l]*x[l],v=x[l]*xx,u=v*xx,p=d[l]*u,t=a[l]*v,f=p+t-c[l];
                __mmask8 ok=todo[l]&ge(B(1.8e-15)*c[l],_mm512_abs_pd(f))&ge(u,B(1.e-30));
                xp[l]=_mm512_mask_mov_pd(xp[l],ok,v);
                q[l]=_mm512_mask_mov_pd(q[l],ok,u);
                todo[l]&=~ok;
                any|=todo[l];
                D h=B(5)*p+B(3)*t;
                x[l]*=B(1)-_mm512_maskz_div_pd(todo[l],f*h,(h*h-f*(B(10)*p+B(3)*t)));
            }
            if(!any)break;
        }
        for(int l=0;l<n;l++){
            bad[l]|=todo[l];
            _mm512_storeu_pd(out+32*k+8*l,q[l]);
        }
    }
    unsigned mask=0;
    for(int l=0;l<n;l++){
        _mm512_storeu_pd(out+32*count+8*l,xp[l]);
        mask|=((unsigned)bad[l])<<(l*8);
    }
    return mask;
}

// Specialize integer group count, preserving all arithmetic in chain5.
unsigned chain9(const double *z,int count,double *out,int lanes){
    switch ((lanes+7)/8) {
        case 4: return fixed9(z,count,out,4);
        case 3: return fixed9(z,count,out,3);
        case 2: return fixed9(z,count,out,2);
        case 1: return fixed9(z,count,out,1);
        default: return ~0u;
    }
}
