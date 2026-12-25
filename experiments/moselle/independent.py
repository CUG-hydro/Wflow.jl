"""Independent adaptive RK8 reference, nondimensional time T=1. No split at the capacity crossing."""
import math, csv,sys
import numpy as np
from scipy.integrate import solve_ivp
def reference(u,k,C,c,tol=2e-12):
    def rhs(t,y):
        return [-k*min(1., max(0.,y[0]/C))**c]
    sol=solve_ivp(rhs,(0.,1.),[u],method='DOP853',rtol=tol,atol=tol*0.05)
    assert sol.success
    return u-sol.y[0,-1]
def closed(u,k,C,c,limited):
    e=min(k,max(0.,u-C));s=u-e
    if k<=e or s<=0:return e
    b=c-1
    return e-s*math.expm1(-math.log1p(b*((k-e if limited else k)/C)*(s/C)**b)/b)
def mode(u,k,C):
    return 'below' if u<=C else 'cross' if u-C<k else 'above'
def grid():
    for C in (0.5,5.,50.,250.):
        for rate in (0.,.001,.05,.2,1.,5.,25.):
            for r in (.05,.3,.7,.9,1.,1.001,1.05,1.2,1.5,2.,4.):
                for c in (4.,8.,11.,14.):
                    yield r*C,rate*C,C,c
def run(rows,name):
    with open(name+'.csv','w') as f:
        w=csv.writer(f)
        w.writerow('U,K,C,c,group,reference,tighter,limited,matched'.split(','))
        for u,k,C,c in rows:
            w.writerow([u,k,C,c,mode(u,k,C),reference(u,k,C,c),reference(u,k,C,c,1.e-13),closed(u,k,C,c,True),closed(u,k,C,c,False)])
def actual():
    rows=list(csv.DictReader(open('layers.csv')))
    groups={}
    for x in rows:
        v=[float(x[l]) for l in ('U','K','C','c')]
        groups.setdefault(mode(*v[:3]),[]).append(v)
    rng=np.random.default_rng(173)
    for a in groups.values():
        for j in rng.choice(len(a),size=min(len(a),300),replace=False):
            yield a[j]
if __name__=='__main__':
    if 'sample' in sys.argv:run(actual(),'rk_sample')
    else:run(grid(),'rk_grid')
