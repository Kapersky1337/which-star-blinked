from pathlib import Path
import csv,hashlib,sys
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from get import read,raw,selected
cat=read('../gaia.csv')
indices={'A':3,'B':0,'C':6,'D':7}
def image(r):
 path=Path(r['expid']+'.fits')
 assert hashlib.sha256(path.read_bytes()).hexdigest()==r['sha256']
 img,h=fits.getdata(path,header=True)
 a=raw[r['expid']]
 assert abs(float(h['OBSJD'])-2400000.5-float(a['mjd']))<.00001
 assert h['FILTER'][-1]==a['filtercode'][-1]
 wcs=WCS(h)
 coords=wcs.all_world2pix([[float(cat[i]['ra']),float(cat[i]['dec'])] for i in indices.values()],0)
 return img.astype(float),h,dict(zip(indices,coords))
def flux(img,x,y,rad):
 xx=int(round(x));yy=int(round(y))
 cut=img[yy-13:yy+14,xx-13:xx+14]
 Y,X=np.mgrid[-13:14,-13:14]
 X=X+xx-x;Y=Y+yy-y
 d2=X*X+Y*Y
 sky=cut[(d2>=64)&(d2<144)]
 assert np.isfinite(sky).sum()>=.95*len(sky)
 bg=np.nanmedian(sky)
 w=np.zeros_like(cut)
 for i in (np.arange(16)-7.5)/16:
  for j in (np.arange(16)-7.5)/16:
   w+=((X+i)**2+(Y+j)**2<rad*rad)/256
 area=(w>0)
 assert np.isfinite(cut[area]).all()
 f=np.sum(w[area]*(cut[area]-bg))
 return f,cut[area].max(),bg
def measure():
 stars=[]; rows=read('sources.csv')
 assert list(selected())==[(r['event'],r['expid'],r['url']) for r in rows]
 for r in rows:
  img,h,pos=image(r)
  for rad in [3,4,5,6]:
   m=dict(event=r['event'],expid=r['expid'],filter=h['FILTER'][-1],radius=rad,seeing=h['SEEING'])
   for s,(x,y) in pos.items():
    f,peak,bg=flux(img,x,y,rad)
    m[s]=round(f,4);m['sat_'+s]=int(peak>=h['SATURATE'])
    m['bg_'+s]=round(bg,3)
    if s!='B':assert f>0 and m['sat_'+s]==0
   stars.append(m)
 def save(fn,m):
  with open(fn+'.csv','w') as f:
   w=csv.DictWriter(f,list(m[0]));w.writeheader();w.writerows(m)
 save('apertures',stars)
 out=[]
 for row in stars:
  if row['expid']!=row['event']:continue
  group=[s for s in stars if s['event']==row['expid'] and s['radius']==row['radius']]
  assert len(group)==5 and row==group[0]
  v={s:np.array([a[s] for a in group]) for s in indices}
  r=dict(expid=row['event'],band=row['filter'],radius=row['radius'])
  for label,f in [('A_vs_CD',v['A']/np.sqrt(v['C']*v['D'])),('A_vs_C',v['A']/v['C']),('A_vs_D',v['A']/v['D']),('C_vs_D',v['C']/v['D'])]:
   z=-2500*np.log10(f); diff=z[0]-np.median(z[1:])
   r[label]=round(float(diff),2)
   if label=='A_vs_CD':
    r['min_single']=round(float(min(z[0]-z[1:])),2)
    r['max_single']=round(float(max(z[0]-z[1:])),2)
    r['loss_pct']=round(float((1-10**(-diff/2500))*100),2)
  out.append(r)
 save('loss',out)
 print('B saturated in',sum(a['sat_B'] for a in stars if a['radius']==4),'of 25 frames')
if __name__=='__main__':measure()
