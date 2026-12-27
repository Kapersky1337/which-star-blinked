from pathlib import Path
import csv,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'orbit'))
from compare import restore
from geometry import gap,overlap,rho
from astropy.io import fits
from astropy.wcs import WCS
import warnings
from scipy.optimize import minimize_scalar
warnings.filterwarnings('ignore',category=Warning,module='astropy')
cs=np.array([4386.36740079,4389.01287017])
with open('../orbit/shape.csv') as source:
 row=list(csv.DictReader(source))[1]
 assert row['series']=='TESS-SPOC' and float(row['radius_ratio'])==.85
 pars=restore(row)
u=np.arange(-.6,.60001,.0002)
templates=[]
for g in [0,gap]:
 yy=overlap(rho(g+u[:,None]+np.arange(-4,5)*200/9/86400,pars),.85).mean(1)
 templates.append(yy/max(yy))
def fit(x,flux,k,shift=0,rob=True):
 a=np.interp(x-shift,u,templates[k])
 D=np.column_stack((np.ones(len(x)),x,-a))
 par=np.linalg.lstsq(D,flux,rcond=None)[0]
 if rob:
  q=flux-D@par;s=1.4826*np.median(abs(q-np.median(q)))
  for i in range(10):
   w=(1+((flux-D@par)/max(.001,1.5*s))**2)**(-.25)
   par=np.linalg.lstsq(D*w[:,None],flux*w,rcond=None)[0]
 r=flux-D@par
 return par,r,D
def measure(x,flux,k):
 b,r,D=fit(x,flux,k)
 s=1.4826*np.median(abs(r-np.median(r)))
 def cost(shift):
  par,rv,_=fit(x,flux,k,shift)
  return np.sum(np.sqrt(1+(rv/(1.5*s))**2)),par
 z=minimize_scalar(lambda x:cost(x)[0],method='bounded',bounds=(-2/24,2/24))
 return b,r,D,s,z.x,cost(z.x)[1]
def save(n,rows):
 with open(n+'.csv','w') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def read():
 with fits.open(sys.argv[1] if len(sys.argv)>1 else 'astrocut.fits') as f:
  a=f[1].data
  t=a['TIME'].astype(float)
  cube=a['FLUX'].astype(float)
  q=a['QUALITY']
  assert f[0].header['SECTOR']==111 and cube.shape==(8228,13,13)
  xa,xb=WCS(f[2].header).all_world2pix([[92.030116525,.70344011],[92.03571669,.71042711]],0)
  mask=(q==0)&np.isfinite(t)&np.isfinite(cube).all((1,2))
  F=cube[mask];Y,X=np.indices((13,13))
  sky=np.median(F[:,(X-xa[0])**2+(Y-xa[1])**2>25],1)
  F-=sky[:,None,None]
  W=np.array([np.exp(-.5*((X-a)**2+(Y-b)**2)/.8**2) for a,b in (xa,xb)])
  return t[mask],np.array([np.sum(F*w,(1,2)) for w in W]),F,xa,xb
if __name__=='__main__':
 t,S,F,xa,xb=read()
 rows=[];plot=[];ctrl=[]
 print(len(t),t.min(),t.max())
 for k,c in enumerate(cs):
  sel=abs(t-c)<.40;x=t[sel]-c
  for name,s in zip('AB',S):
   b,r,D,sig,offset,free=measure(x,s[sel],k)
   least=fit(x,s[sel],k,rob=False)[0]
   row=dict(event=['shallow','deep'][k],position=name,n=len(x),flux=b[0],loss=b[2],ppt=1000*b[2]/b[0],err=sig,peak_offset_min=1440*offset,free_loss=free[2],least_squares=least[2])
   print(row,flush=True)
   rows.append(row)
   if name=='B':continue
   for i,dx in enumerate(x):
    plot.append(dict(event=k,offset_hours=dx*24,loss=b[0]+b[1]*dx-s[sel][i],fixed=-D[i,2]*b[2]))
   for m in np.arange(t[0]+.4,t[-1]-.4,.04):
    if min(abs(cs-m))<.55:continue
    mask=abs(t-m)<.4;xx=t[mask]-m
    if len(xx)<.70*.8*432 or min(sum(abs(xx)<.075),sum(xx<-.15),sum(xx>.15))<40:continue
    base,rr,dd=fit(xx,s[mask],k)
    ctrl.append(dict(event=k,t=m,n=len(xx),depth=base[2],ppt=1000*base[2]/base[0]))
   v=np.array([r['depth'] for r in ctrl if r['event']==k])
   print('control',len(v),sum(v>=b[2]),sum(v<=-b[2]),np.percentile(v,[0,1,50,99,100]))
 save('fixed',rows);save('data',plot);save('control',ctrl)
