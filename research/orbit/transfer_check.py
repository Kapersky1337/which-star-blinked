from compare import *
times={r['expid']:float(r['bjd_minus_2457000']) for r in table('times')}
r=[a for a in table('loss') if a['band']=='r' and a['radius']=='4']
a=np.array([phase(times[q['expid']]) for q in r])
d=np.array([float(q['loss_pct']) for q in r])
checks=[]
for row in table('shape'):
 p=restore(row);k=float(row['radius_ratio'])
 f=overlap(rho(gap+a,p),k)
 before=d[0]*f/f[0]
 v=[]
 for i in range(3):
  train=np.arange(3)!=i
  v.append(f[i]*(f[train]@d[train])/(f[train]@f[train]))
 base=(sum(d)-d)/2
 checks.append(dict(series=row['series'],k=k,anchor2018_predict2021=before[1],anchor2018_predict2024=before[2],loo2018=v[0],loo2021=v[1],loo2024=v[2],loo_rmse=np.mean((d-v)**2)**.5,flat_rmse=np.mean((d-base)**2)**.5))
with open('anchor.csv','w') as f:
 w=csv.DictWriter(f,list(checks[0]));w.writeheader();w.writerows(checks)
for name in list(checks[0])[2:]:
 v=[z[name] for z in checks]
 print(name,np.round([min(v),np.median(v),max(v)],2))
print(checks[1])
print(sum(float(q['lower_flux'])>1 for q in table('transfer')))
