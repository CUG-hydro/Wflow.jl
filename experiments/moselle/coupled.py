"""Alternative physically plausible boundary condition. Interlayer inputs are continuous."""
from independent import closed
import numpy as np, csv
from scipy.integrate import solve_ivp
def experiment(a,rtol):
    u,k,C,c,qs=a.T
    initial=u.copy(); initial[1:]-=qs[:-1]
    assert np.min(initial)>-1.e-10
    def rhs(t,y):
        f=k*np.minimum(1.,np.maximum(0.,y[:-1]/C))**c
        return np.diff(np.r_[0.,f,0.])*(-1.)
    result=solve_ivp(rhs,(0.,1.),np.r_[initial,0.],method='DOP853',rtol=rtol,atol=rtol*.03)
    assert result.success
    end=result.y[:,-1]
    def sequential(limited):
        f=0.;res=[]
        for s,rate,cap,p in zip(initial,k,C,c):
            start=s+f
            f=closed(start,rate,cap,p,limited)
            res.append(start-f)
        return np.r_[res,f]
    return end,np.r_[u-qs,qs[-1]],sequential(False),sequential(True)
def main():
    groups={}
    for row in csv.DictReader(open('layers.csv')):
        key=(int(row['day']),int(row['cell']))
        groups.setdefault(key,[]).append([float(row[k]) for k in ('layer','U','K','C','c','Qoriginal')])
    valid=[k for k,x in groups.items() if len(x)>=2]
    rng=np.random.default_rng(291)
    with open('coupled.csv','w') as f:
        w=csv.writer(f)
        w.writerow('day,cell,layers,ref_change,reference_bottom,orig_bottom,matched_bottom,limited_bottom,orig_max_state,matched_max_state,limited_max_state'.split(','))
        for idx in rng.choice(len(valid),min(300,len(valid)),replace=False):
            key=valid[idx]
            a=np.array(sorted(groups[key]))
            assert np.array_equal(a[:,0],np.arange(1,len(a)+1))
            a=a[:,1:]
            base=experiment(a,1.e-9)[0]
            ref,*methods=experiment(a,2.e-11)
            w.writerow([*key,len(a),max(abs(base-ref)),ref[-1],*[z[-1] for z in methods],*[max(abs(ref[:-1]-z[:-1])) for z in methods]])
if __name__=='__main__': main()
