import json,datetime as dt,urllib.request,pathlib
url=pathlib.Path('observations_url.txt').read_text().strip()
src=pathlib.Path('observations.json')
if not src.exists():urllib.request.urlretrieve(url,src)
obs={r['date_obs_elab']:r for r in json.loads(src.read_text())['data'] if r['code_station']=='A793061001'}
assert len(obs)==366
with open('qobs.txt','w') as f:
 for i in range(366):
  r=obs[str(dt.date(2000,1,1)+dt.timedelta(days=i))]
  print(r['resultat_obs_elab']/1000 if r['code_qualification']==20 else 'NaN',file=f)
