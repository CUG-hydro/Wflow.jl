import csv, math, statistics as st
from pathlib import Path
windows=[range(d,d+18) for d in [34,55,146]]
days=[d for win in windows for d in win]
obs=list(map(float,Path('qobs.txt').read_text().splitlines()))
def read(file):
    with open(file+'.csv') as f:return list(csv.DictReader(f))
def values(a,key):return [float(x[key]) for x in a]
def score(data,subset):
    bymethod={}
    for row in data:
        if int(row['day']) in subset:
            bymethod.setdefault(row['method'],[]).append(row)
    base=bymethod['v6']
    q0=values(base,'Q')
    out=[]
    for tag,rows in bymethod.items():
        assert [int(r['day']) for r in rows]==list(subset)
        q=values(rows,'Q')
        err=[abs(x-y) for x,y in zip(q,q0)]
        pairs=[(x,obs[d-1]) for x,d in zip(q,subset) if math.isfinite(obs[d-1])]
        mu=st.mean(y for x,y in pairs)
        nse=1-sum((x-y)**2 for x,y in pairs)/sum((y-mu)**2 for x,y in pairs)
        stats=[st.mean(values(rows,'mean_abs_'+k)) for k in ('unsat','sat')]+[max(values(rows,'max_'+k)) for k in ('unsat','sat')]
        out.append([subset[0],subset[-1],tag,max(q),subset[q.index(max(q))],sum(q)*86400,100*(max(q)/max(q0)-1),q.index(max(q))-q0.index(max(q0)),100*(sum(q)/sum(q0)-1),max(err),st.mean(err),*stats,len(pairs),nse])
    return out
def evaluate(file,periods):
    rows=read(file)
    res=[row for subset in periods for row in score(rows,subset)]
    with open(file+'_metrics.csv','w') as f:
        w=csv.writer(f)
        w.writerow('start,end,method,peak_m3s,peak_day,volume_m3,peak_pct,day_shift,volume_pct,max_dQ,mae_Q,mae_unsat_mm,mae_sat_mm,max_unsat_mm,max_sat_mm,n_obs,NSE'.split(','))
        w.writerows(res)
    for tag in dict.fromkeys(x[2] for x in res):
        a=[x for x in res if x[2]==tag]
        print(file,tag,'max abs peak%, day shift, volume%, Q, unsat, sat:',*[round(max(abs(x[k]) for x in a),9) for k in (6,7,8,9,13,14)])
    return res
