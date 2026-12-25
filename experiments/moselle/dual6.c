// Two independent eight-cell groups. Commit both only after successful evaluation.
#include "tile.c"
int dual6(double *p,const double *table){
    I n=_mm512_loadu_si512(p+8),m=_mm512_loadu_si512(p+64);
    int end=_mm512_reduce_max_epi64(_mm512_max_epi64(n,m));
    D u=_mm512_loadu_pd(p+16),f=_mm512_loadu_pd(p+24);
    D v=_mm512_loadu_pd(p+72),g=_mm512_loadu_pd(p+80);
    D a=_mm512_loadu_pd(p+32),b=_mm512_loadu_pd(p+88);
    D cap=_mm512_loadu_pd(p+40),cap2=_mm512_loadu_pd(p+96);
    D c=_mm512_loadu_pd(p+48),d=_mm512_loadu_pd(p+104);
    int bad=0;
    for(int k=0;k<end;k++){
        D x=u/cap,y=v/cap2;
        D h=power8(x,c,table,&bad),j=power8(y,d,table,&bad);
        if(bad)return 1;
        D t=_mm512_min_pd(u,a*_mm512_min_pd(h,B(1)));
        D s=_mm512_min_pd(v,b*_mm512_min_pd(j,B(1)));
        __mmask8 A=_mm512_cmpgt_epi64_mask(n,K(k)),B2=_mm512_cmpgt_epi64_mask(m,K(k));
        u=_mm512_mask_sub_pd(u,A,u,t);
        f=_mm512_mask_add_pd(f,A,f,t);
        v=_mm512_mask_sub_pd(v,B2,v,s);
        g=_mm512_mask_add_pd(g,B2,g,s);
    }
    _mm512_storeu_pd(p+16,u);_mm512_storeu_pd(p+24,f);
    _mm512_storeu_pd(p+72,v);_mm512_storeu_pd(p+80,g);
    return 0;
}
