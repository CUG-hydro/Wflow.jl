from assess import *
rows=read('sample_check')
assert len(rows)==108 and all(int(r['fields'])==199 for r in rows)
assert [x['Q'] for x in rows if x['method']=='v6']==[x['Q'] for x in rows if x['method']=='check']
pop=read('material')[0]
assert pop['total']==read('population')[0]['total'] and pop['positive']==read('population')[0]['over']
print('counts',pop)
a=read('layers');b=read('convergence')
assert len(a)==len(b)
def key(x):return tuple(float(x[s]) for s in ('U','K','C','c'))
mapping={key(x):z for x,z in zip(a,b)}
for method in ('limited','matched'):
 r=read('rk_sample')
 delta=max(abs(float(mapping[key(x)][method])-float(x['tighter'])) for x in r)
 print(method,'Julia vs independent sample max error mm',delta)
 if method=='limited':assert delta<1.e-6
u=col(a,'U')
for name in ['d200','d100','d050','d010','d001','limited']:
 print('completely drained',name,int(sum((u>0)&(u==col(b,name)))))
print('original emptied and limited retained >1mm',int(sum((u==col(b,'d200'))&(u-col(b,'limited')>1))))
for tag,z in groups(b):
 if tag=='all':
  errs=[abs(col(z,s)-col(z,'matched')).mean() for s in ('d200','d100','d050','d010','d001')]
  assert all(x>y for x,y in zip(errs,errs[1:]))
for step in (.2,.01,.001,.0001,.00001):
 data=[x for x in read('stress') if float(x['delta'])==step]
 print('stress',step,len(data),*[max(abs(col(data,j)-col(data,k))) for j,k in [('matched','original_euler'),('limited','limited_euler'),('limited','original_euler')]])
coupled=read('coupled')
assert len(coupled)==300
print('profiles with reduced bottom error',sum(abs(col(coupled,'limited_bottom')-col(coupled,'reference_bottom'))<abs(col(coupled,'orig_bottom')-col(coupled,'reference_bottom'))))
assert len(read('basin'))==324 and len(read('yearval'))==1098
assert [float(x['Q']) for x in read('yearval') if x['method']=='v6']==list(col(read('annual6'),'V6'))
annual=[x for x in read('yearval') if x['method']=='limited']
print('limited vs matched max annual Q difference',max(abs(col(annual,'Q')-col([x for x in read('yearval') if x['method']=='matched'],'Q'))))
