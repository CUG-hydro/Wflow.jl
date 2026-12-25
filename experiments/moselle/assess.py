from pathlib import Path
import numpy as np, csv
def read(file):
    with open(file+'.csv') as f:return list(csv.DictReader(f))
def col(a,k):
    x=np.array([float(r[k]) for r in a])
    assert np.isfinite(x).all()
    return x
def save(file,header,rows):
    with open(file+'.csv','w') as f:
        w=csv.writer(f);w.writerow(header.split(','));w.writerows(rows)
def groups(a):
    for group in ['all','below','cross','above']:
        b=[x for x in a if group=='all' or x['group']==group]
        if b:yield group,b
def stats():
    stats=[]
    for f in ('rk_grid','rk_sample'):
        for tag,a in groups(read(f)):
            ref=col(a,'tighter')
            for k in ('reference','limited','matched'):
                err=abs(col(a,k)-ref)
                stats.append([f,tag,k,len(err),err.mean(),max(err)])
                if k=='limited':assert max(err)<1e-6
    save('rk_stats','source,group,method,count,MAE_mm,max_abs_mm',stats)
    a=read('convergence')
    layers=read('layers')
    assert len(a)==len(layers)
    assert np.max(abs(col(a,'d200')-col(layers,'Qoriginal')))<1.e-9
    print('population',read('population'),'n',len(a),'max balance',max(col(a,'max_balance')))
    table=[]
    for tag,b in groups(a):
        for kind,goal in [('d','matched'),('l','limited'),('d','limited')]:
            ref=col(b,goal)
            for dx in ('200','100','050','010','001'):
                err=abs(col(b,kind+dx)-ref)
                table.append([tag,len(b),kind,goal,int(dx)/1000,err.mean(),np.sqrt(np.mean(err**2)),np.quantile(err,.95),max(err)])
    save('convergence_stats','group,count,scheme,target,step_mm,MAE_mm,RMSE_mm,p95_mm,max_abs_mm',table)
    data=read('coupled')
    assert len(data)==300
    print('coupled RK sensitivity',max(col(data,'ref_change')))
    out=[]
    for method in ('orig','matched','limited'):
        err=abs(col(data,method+'_bottom')-col(data,'reference_bottom'))
        mx=col(data,method+'_max_state')
        out.append([method,len(data),err.mean(),max(err),mx.mean(),max(mx)])
    save('coupled_stats','method,n,bottom_mae_mm,bottom_max_mm,mean_largest_layer_error_mm,max_layer_error_mm',out)
def basin(file,base):
    rows=read(file)
    obs=np.array(list(map(float,Path('qobs.txt').read_text().splitlines())))
    def get(tag):return [x for x in rows if x['method']==tag]
    ref=get(base)
    days=col(ref,'day').astype(int)
    assert days.tolist()==(list(range(1,367)) if file=='yearval' else [x for d in (34,55,146) for x in range(d,d+18)])
    y=obs[days-1]
    ok=np.isfinite(y)
    qref=col(ref,'Q');out=[]
    for tag in dict.fromkeys(x['method'] for x in rows):
        a=get(tag)
        assert np.array_equal(days,col(a,'day'))
        q=col(a,'Q')
        err=abs(q-qref)
        nse=1-((q[ok]-y[ok])**2).sum()/((y[ok]-y[ok].mean())**2).sum()
        out.append([tag,len(q),ok.sum(),nse,err.mean(),max(err),100*(sum(q)/sum(qref)-1),col(a,'mean_abs_unsat').mean(),col(a,'mean_abs_sat').mean(),max(col(a,'max_unsat')),max(col(a,'max_sat'))])
    save(file+'_stats','method,days,nobs,NSE,MAE_Q,max_abs_Q,volume_pct,MAE_unsat_mm,MAE_sat_mm,max_unsat_mm,max_sat_mm',out)
if __name__=='__main__':
    stats()
    basin('basin','matched')
    basin('yearval','v6')
