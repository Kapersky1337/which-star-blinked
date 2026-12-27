from astropy.io import fits
from astropy.wcs import WCS
import numpy as np,csv
from pathlib import Path
import hashlib
assert hashlib.sha256(Path('plan.md').read_bytes()).hexdigest() in Path('frozen.txt').read_text()
import os
path=Path(os.environ.get('TESS111','inputs/astrocut.fits'))
d=fits.getdata(path,1)
w=WCS(fits.getheader(path,2))
A,B=w.all_world2pix([[92.0301168,.703441],[92.035717639,.7104279708]],0)
u=B-A
mid=(A+B)/2
Y,X=np.indices((13,13))
rr=np.hypot(X-mid[0],Y-mid[1])
t=d['TIME'].astype(float)
a=d['FLUX'].astype(float)
q=d['QUALITY']
valid=np.isfinite(t)&np.isfinite(a).all(axis=(1,2))
good=(q==0)&valid
events=dict(shallow=4386.36740079,deep=4389.01287017)
if __name__=='__main__':
 print('star A,B, physical A B',A,B,A+[581,882],B+[581,882], 'norm',np.linalg.norm(u))
 print('finite valid',valid.sum())
 for label,c in events.items():
  for j,k in [(-.36,-.16),(-.0847,.0847),(.16,.36)]:
   m=(t>=c+j)&(t<=c+k)
   print(label,j,'N',m.sum(),'Q0',sum(good&m),np.unique(q[m],return_counts=True))
 print(np.median(a[good],axis=0)[3:10,3:10].round(1))
