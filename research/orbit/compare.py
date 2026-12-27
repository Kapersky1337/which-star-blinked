from geometry import *
def table(name):return list(csv.DictReader(open(name+'.csv')))
def restore(row):
 e=float(row['e']);omega=np.deg2rad(float(row['omega_deg']))
 p=np.array([float(row['short_shift']),float(row['gap_shift']),e*np.sin(omega),float(row['sum_r_over_a']),np.cos(np.deg2rad(float(row['inc_deg'])))])
 assert abs(parameters(p)[0]-e)<1.e-10
 return p
def phase(t):return (t-1486.45488281+.5*period)%period-.5*period
if __name__=='__main__':
 rows=table('shape')
 times={r['expid']:float(r['bjd_minus_2457000']) for r in table('times')}
 r=[a for a in table('loss') if a['band']=='r' and a['radius']=='4']
 a=np.array([phase(times[q['expid']]) for q in r])
 d=np.array([float(q['loss_pct']) for q in r])
 print(a*24,d)
 res=[]
 for row in rows:
  p=restore(row);k=float(row['radius_ratio'])
  f=overlap(rho(gap+a,p),k)
  coef=f@d/(f@f)
  pr=coef*f
  mx=np.array([max(overlap(rho(np.linspace(-.05,.05,1001)+dt,p),k)) for dt in [0,gap]])
  factors=np.array([float(row['peak_shallow']),float(row['peak_deep'])])/mx
  lower_flux=np.max(factors)+np.min(factors)/k**2
  res.append(dict(series=row['series'],k=k,lower_flux=lower_flux,p1=pr[0],p2=pr[1],p3=pr[2],rmse=np.mean((pr-d)**2)**.5))
  if k==.85:print(row['series'],pr.round(1),round(lower_flux,3),round(coef,1))
 with open('transfer.csv','w') as out:
  w=csv.DictWriter(out,list(res[0]));w.writeheader();w.writerows(res)
