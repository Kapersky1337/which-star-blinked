"""Check a geometric interpretation of two dips. No stellar masses, radii or velocities are measured here."""
import csv,json
import numpy as np
from scipy.optimize import least_squares,brentq
from pathlib import Path
period=20.15665269
gap=1486.45488281-1483.80941343
def arc(x):return (np.arccos(x)-x*np.sqrt(1-x*x))/np.pi
def parameters(p):
 # tau,short gap correction [days], h=e sin(omega), radius sum/a, cosine of i
 tau,delta,h,rs,c=p
 x=brentq(lambda x:arc(x)-(gap+delta)/period,0,1)
 k=x*np.sqrt(1-h*h)
 e=np.hypot(h,k);w=np.arctan2(h,k)
 f=-np.pi/2-w
 E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2))
 return e,w,E-e*np.sin(E),rs,c
def rho(t,p):
 e,w,m,r,c=parameters(p)
 M=m+(t-p[0])*(2*np.pi/period)
 E=M.copy()
 for j in range(8):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 X=np.cos(E)-e;Y=np.sqrt(1-e*e)*np.sin(E)
 return np.hypot(X*np.cos(w)-Y*np.sin(w),c*(X*np.sin(w)+Y*np.cos(w)))/r
def overlap(z,k):
 # Overlap in units of the smaller disc's area
 d=np.clip(z*(1+k),1-k+1.e-11,1+k-1.e-11)
 a=(d*d+1-k*k)/(2*d)
 b=(d-a)/k
 return (np.arccos(np.clip(a,-1,1))+k*k*np.arccos(np.clip(b,-1,1))-d*np.sqrt(np.maximum(0,1-a*a)))/(np.pi*k*k)
def fit(series,k):
 groups=[r for r in data if r['series']==series]
 A=[];bounds=[0]
 for g in groups:
  x=np.array(g['x']);y=np.array(g['a'])
  b=np.column_stack([x*0+1,x])
  detr=np.eye(len(x))-b@np.linalg.pinv(b)
  A.append((detr,detr@y,g['sd']))
  bounds.append(bounds[-1]+len(x))
 t=np.concatenate([(np.array(g['x'])+gap*g['deep'])[:,None]+(np.arange(9)-4)*g['dt']/9 for g in groups])
 def evaluate(p,detail=False):
  shapes=overlap(rho(t,p),k).mean(axis=1)
  res=[];profiles=[]
  for i,((q,y,s),g) in enumerate(zip(A,groups)):
   shape=shapes[bounds[i]:bounds[i+1]]
   z=q@shape
   depth=max(0,z@y/(z@z+1.e-15))
   res.extend((y-depth*z)/s)
   if detail:
    base=np.array(g['a'])-y+depth*(z-shape)
    profiles.append(dict(series=series,sector=g['sector'],deep=g['deep'],x=g['x'],y=(np.array(g['a'])-base).tolist(),model=(depth*shape).tolist(),sd=s,depth=depth*max(shape)))
  if detail:return profiles
  return np.array(res)
 candidates=[]
 for c in [.00001,.014,.035]:
  p0=np.array([0,0,-.15,.042,c])
  result=least_squares(evaluate,p0,bounds=([-.04,-.055,-.5,.016,0],[.04,.055,.2,.1,.083]),loss='soft_l1',f_scale=1.5,max_nfev=120)
  candidates.append(result)
 result=min(candidates,key=lambda z:z.cost)
 p=result.x;e,w,m,rs,c=parameters(p)
 ttest=np.arange(-.35,.35,1/1440)
 z=np.array([rho(ttest+d,p) for d in [0,gap]])
 dur=np.sum(z<1,axis=1)/60
 pp=evaluate(p,True)
 return dict(series=series,radius_ratio=k,e=e,omega_deg=np.degrees(w),sum_r_over_a=rs,inc_deg=np.degrees(np.arccos(c)),short_shift=p[0],gap_shift=p[1],shallow_hours=dur[0],deep_hours=dur[1],cost=result.cost,n=len(result.fun),success=result.success,peak_shallow=pp[0]['depth'],peak_deep=pp[1]['depth']),pp
if __name__=='__main__':
 data=json.load(open('profiles.json'))
 rows=[];fits=[]
 for series in ['TESS-SPOC','QLP','TFA1','TFA2','TFA3','IRM1','IRM2','IRM3']:
  for k in [.65,.85,1.]:
   row,plots=fit(series,k)
   print(series,k,*(round(row[q],4) for q in ['e','omega_deg','inc_deg','shallow_hours','deep_hours','cost','peak_shallow','peak_deep']),row['success'],flush=True)
   rows.append(row)
   if k==.85:fits.extend(plots)
 with open('shape.csv','w') as file:
  wr=csv.DictWriter(file,list(rows[0]));wr.writeheader();wr.writerows(rows)
 Path('fits.json').write_text(json.dumps(fits))
