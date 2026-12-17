import zipfile,re,sys,numpy as np,pandas as pd
from pathlib import Path
if len(sys.argv) != 3: raise SystemExit("Usage: python scripts/prepare_lowestoft.py INPUT_ZIP OUTPUT_DIR")
out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
from scipy.optimize import minimize
z=zipfile.ZipFile(sys.argv[1]); pat=re.compile(r'^\s*\d+\)\s+(\d{4}/\d\d/\d\d)\s+(\d\d:\d\d:\d\d)([A-Z]?)\s+(-?\d+\.\d+)([A-Z]?)')
rows=[]; audit=[]; mats={}; events=[]
for y in range(1964,2015):
 a=[]; section=0
 for l in z.read(f'{y}LOW.txt').decode().splitlines():
  if l.startswith('Port:'):section+=1
  m=pat.match(l)
  if m:a.append((*m.groups(),section))
 d=pd.DataFrame(a,columns=['date','time','tf','height','flag','section']);d['height']=d.height.astype(float);d['timestamp']=pd.to_datetime(d.date+' '+d.time); d=d[d.timestamp.dt.year==y]; good=d[(d.tf=='')&(d.flag=='')&(d.height!=-99)]; dup=good.timestamp.duplicated().sum(); audit.append(dict(year=y,rows=len(d),unflagged=len(good),missing=(d.flag=='N').sum(),improbable=(d.flag=='M').sum(),interpolated=(d.flag=='T').sum(),duplicates=dup,sections=section));
 if dup: print('duplicate',y,good[good.timestamp.duplicated(False)].groupby('section').height.agg(['size','min','max']))
 # primary first section, fallback second only if primary missing
 for variant in ['strict','includeT']:
  g=d[(d.tf=='') & d.flag.isin([''] if variant=='strict' else ['','T']) & (d.height!=-99)].drop_duplicates('timestamp',keep='first'); t=g.timestamp.to_numpy().astype('datetime64[s]').astype('int64'); v=g.height.to_numpy(); ids=np.argsort(-v,kind='stable'); selected=[]
  for i in ids:
   if all(abs(t[i]-t[j])>30*3600 for j in selected):selected.append(i)
   if len(selected)==125:break
  mats.setdefault(variant,[]).append(v[selected]);
  if variant=='strict':
   for r,i in enumerate(selected,1):events.append([y,r,g.timestamp.iloc[i],v[i]])
 print(y,len(good),len(selected)) if len(selected)<125 else None
for k,x in mats.items():
 x=np.array(x); print(k,x.shape)
 def nll(p):
  mu,logs,xi=p;s=np.exp(logs); a=(x[:,:33]-mu)/s; t=1+xi*a
  if np.any(t<=0):return 1e30
  w=np.log1p(xi*a)/xi if abs(xi)>1e-9 else a
  return x.shape[0]*33*logs+np.exp(-w[:,-1]).sum()+(1+xi)*w.sum()
 fit=minimize(nll,[3.462,np.log(.21),-.017],method='Nelder-Mead',options={'xatol':1e-11,'fatol':1e-9}); print(fit.success,fit.x[0],np.exp(fit.x[1]),fit.x[2],fit.fun)
 if k=='strict':pd.DataFrame(x,index=range(1964,2015),columns=[f'r{i}' for i in range(1,126)]).rename_axis('year').to_csv(out/'Lowestoft_1964_2014_R125.csv')
pd.DataFrame(audit).to_csv(out/'Lowestoft_QC.csv',index=False);pd.DataFrame(events,columns=['year','order','timestamp_UTC','sea_level_m_ACD']).to_csv(out/'Lowestoft_events_R125.csv',index=False)
print(pd.DataFrame(audit).sum());print(pd.DataFrame(audit).sort_values('unflagged').head())
