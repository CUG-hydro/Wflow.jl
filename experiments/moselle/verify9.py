from metrics9 import *
def timing(name,n,reps,strict=False,ds=days):
    rows=read(name)
    assert len(rows)==len(ds)*reps*n,(name,len(rows))
    by={}
    for x in rows:by.setdefault((x['method'],x['rep']),[]).append(x)
    assert len(by)==n*reps
    ref={int(x['day']):x['Q'] for x in next(iter(by.values()))}
    for g,a in by.items():
        assert sorted(int(x['day']) for x in a)==ds
        if strict:assert all(int(x['fields'])==199 and ref[int(x['day'])]==x['Q'] for x in a)
    methods=list(dict.fromkeys(g[0] for g in by))
    def total(rows,cols):return sum(sum(float(x[k]) for k in cols) for x in rows)
    result={}
    for tag in methods:
        groups=[v for k,v in by.items() if k[0]==tag]
        cols=['input','land','sub','slope','river','balance']
        wall=[total(v,cols) for v in groups]
        t=st.mean(wall)
        details=[st.mean([total(v,[x]) for v in groups]) for x in cols+['cpu']]
        result[tag]=(t,details,wall)
    for tag,(t,details,wall) in result.items():
        paired=[x/y for x,y in zip(result[methods[0]][2],wall)]
        out.writerow([name,tag,reps,len(ds),t,*details,methods[0],st.median(paired),result['native'][0]/t if 'native' in result else ''])
        print(name,tag,'avg_s',round(t,6),'land_s',round(details[1],6),'sub_s',round(details[2],6),'paired speedup',*[round(a,4) for a in paired])
    if 'native' in result:print('native over each',[(tag,round(result['native'][0]/v[0],5)) for tag,v in result.items()])
with open('overview9.csv','w') as f:
    out=csv.writer(f)
    out.writerow('test,method,reps,days,wall,input,land,sub,slope,river,balance,cpu,base,median_paired_speedup,native_over_method'.split(','))
    timing('blocks9',4,1,False,[d for win in windows for d in win[:6]])
    timing('sub9',3,1,True)
    timing('strict9',2,2,True)
    timing('trial9',4,1)
    timing('repeat9',2,3)
    timing('reuse9',2,2,True)
    timing('routing9',2,2,True)
    timing('combined9',2,1,True)
    timing('final9',5,1)
for name in ('trial9','final9'):evaluate(name,windows)
evaluate('year9',[range(1,367)])
yr=read('year9')
assert len(yr)==1464
def delta(x,y):return max(abs(i-j) for i,j in zip(x,y))
def flows(r,tag):return values([x for x in r if x['method']==tag],'Q')
assert flows(yr,'v6')==flows(yr,'strict9')==values(read('annual6'),'V6')
for name in ('trial9','year9'):
    print(name,'v8 vs v9 max abs Q',delta(flows(read(name),'v8'),flows(read(name),'v9')))
print('year v9 vs v8 max unsat, sat',max(values(yr,'vs8_max_unsat')),max(values(yr,'vs8_max_sat')))
for tag in ['original','flat','flat_newton']:
    a=[r for r in read('profile9') if r['method']==tag]
    print('profile',tag,*[sum(values(a,k)) for k in ('prep','ssf','post')])
print('numeric',read('numeric9'))
print('cache',read('precompute9'))
def fit(tag):
    losses=read('fit9_'+tag)
    w=list(map(float,Path('params9_'+tag+'.txt').read_text().splitlines()))
    assert len(losses)==6 and len(w)==21
    return [float(x[k]) for x in losses for k in ('plus','minus')],w
for row in read('time9')+read('timepair9'):
    tag=row['method']
    baseline='v6' if tag in ('v6','strict9') else 'v8'
    a,b=fit(tag);c,d=fit(baseline)
    print('train',row,'loss & weights vs',baseline,delta(a,c),delta(b,d))
assert fit('v6')==fit('strict9')
assert fit('base9')==fit('cached9')==fit('v9')
rec=read('rescore9')
assert len(rec)==162
y=values(rec[:54],'obs')
for tag in ('v6','v8','v9'):
    rows=[r for r in rec if r['weights']==tag]
    assert [int(r['day']) for r in rows]==days
    q=values(rows,'Q')
    loss=st.mean(sum((x-z)**2 for x,z in zip(q[i:i+18],y[i:i+18]))/sum(z*z for z in y[i:i+18]) for i in (0,18,36))
    print('rescore via V6',tag,loss,'max dQ',delta(q,values(rec[:54],'Q')))
hot=read('warm9')
assert len(hot)==2
for row in hot:
    pairs=read('hot9_'+row['method'])
    assert len(pairs)==6 and [float(r[c]) for r in pairs for c in ('plus','minus')]==fit('v9')[0]
    print('warm training',row)
print('slim build',read('slim9'))
review=read('candidate_review_combined')
assert len(review)==54 and [int(x['day']) for x in review]==days
assert Path('candidate_weights_combined.txt').read_text()==Path('params9_v9.txt').read_text()
assert values(review,'V6')==[float(x['Q']) for x in rec if x['weights']=='v9']
print('Combined vs strict, same trained parameters max abs Q',delta(values(review,'fitted_solver'),values(review,'V6')))
