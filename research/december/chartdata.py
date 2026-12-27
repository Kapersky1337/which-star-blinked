"""Build the figures from 13 by 13 Sector 111 flux maps. Each panel uses one independent time window on the same detector."""
from pathlib import Path
import sys,json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
inputpath=Path(sys.argv[1]) if len(sys.argv)>1 else Path('astrocut.fits')
f=fits.open(inputpath)
d=f[1].data
t=d['TIME'].astype(float)
q=d['QUALITY']
cube=d['FLUX'].astype(float)
assert f[0].header['SECTOR']==111 and f[0].header['CAMERA']==1 and f[0].header['CCD']==4
centers=np.array([1483.80941343,1486.45488281])+144*20.15665269
A,B=WCS(f[2].header).all_world2pix([[92.030116525,.70344011],[92.03571669,.71042711]],0)
valid=np.isfinite(t)&np.isfinite(cube).all(axis=(1,2))
good=valid&(q==0)
train=good&(np.min(abs(t[:,None]-centers),axis=1)>.6)
base=np.median(cube[train],axis=0)
sky=base<=np.quantile(base,.25)
common=np.median((cube-base)[:,sky],axis=1)
data=cube-common[:,None,None]
def calc(j,mask):
 x=t-centers[j]
 left=mask&(x>=-.42)&(x<-.18)
 right=mask&(x>.18)&(x<=.42)
 inside=mask&(abs(x)<=.07)
 l=np.median(data[left],0)
 r=np.median(data[right],0)
 x1=np.median(x[left]);x2=np.median(x[right]);frac=(np.median(x[inside])-x1)/(x2-x1)
 delta=l+(r-l)*frac-np.median(data[inside],0)
 patch=delta[6:8,6:8]
 summ=lambda y:y[...,6:8,6:8].sum(axis=(-1,-2))
 series=summ(l)+(summ(r)-summ(l))*(x-x1)/(x2-x1)-summ(data)
 pts=[]
 for k in range(-20,20):
  sel=mask&(x*72>=k)&(x*72<k+1)
  if sum(sel)>=2:pts.append([round(np.median(x[sel])*24,4),round(np.median(series[sel]),3),int(sum(sel))])
 core=delta[4:10,3:10]
 print(j,int(sum(inside)),patch.sum(),np.unravel_index(np.argmax(delta),delta.shape),min(q[abs(x)==min(abs(x))]),np.array(pts)[:,1].min(),np.array(pts)[:,1].max())
 return dict(n=int(sum(inside)),total=int(sum(valid&(abs(x)<=.07))),loss=round(float(patch.sum()),2),pix=core.round(4).tolist(),pts=pts)
out=dict(A=A.tolist(),B=B.tolist(),centers=centers.tolist(),panels=[[calc(j,s) for j in [0,1]] for s in [good,valid]])
Path('panels.json').write_text(json.dumps(out,separators=(',',':')))
