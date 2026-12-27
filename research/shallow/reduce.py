"""Repeat the ZTF pixel measurements for every shallow window in this sample."""
from pick import z,picks,read
from pathlib import Path
import numpy as np,os,sys,csv
here=Path.cwd()
sys.path.insert(0,str((z/'centroid').resolve()))
import localize as l, perturb
l.FRAMES=here/'frames'
l.BASE=here
os.chdir(z/'frames')
sys.path.insert(0,str(Path.cwd()))
import flux
os.chdir(here)
from astropy.io import fits
from astropy.wcs import WCS
def read_frame(r):
 path=l.FRAMES/(r['expid']+'.fits')
 img,h=fits.getdata(path,header=True)
 wcs=WCS(h)
 coords=wcs.all_world2pix([[float(flux.cat[i]['ra']),float(flux.cat[i]['dec'])] for i in flux.indices.values()],0)
 return img.astype(float),h,dict(zip(flux.indices,coords))
def amplitude(parts):
 diff,psf=np.mean(parts,axis=0)
 return float((diff[l.core]*psf[l.core]).sum()/np.sum(psf[l.core]**2))
def all_parts(frames):
 parts=[];rows=[];ap=[]
 for a in frames:
  if a['id']!=a['event']:continue
  group=[b for b in frames if b['event']==a['id'] and b is not a]
  assert len(group)==4
  tag=dict(event=a['id'],band=a['band'],hours=round(next(x['hours'] for x in picks if x['event']==a['id']),5))
  test=[l.difference(a,b,'A','CD',5) for b in group]
  parts.append(np.mean(test,axis=0))
  fit=l.collect(test)
  row=dict(**tag,seeing=a['seeing'],fixed=amplitude(test),**fit)
  rows.append(row)
  print(tag,'fixed',round(row['fixed'],4),'unconstrained',fit)
  ag=[read_frame(r) for r in read('sources.csv') if r['event']==a['id']]
  for radius in (3,4,5,6):
   m={}
   for star in 'ACD':
    vals=[]
    for img,h,pos in ag:
     f,peak,_=flux.flux(img,*pos[star],radius)
     assert f>0 and peak<h['SATURATE']
     vals.append(f)
    m[star]=np.asarray(vals)
   def loss(r):return 1-r[0]/np.exp(np.median(np.log(r[1:])))
   ap.append(dict(**tag,radius=radius,CD=loss(m['A']/np.sqrt(m['C']*m['D'])),C=loss(m['A']/m['C']),D=loss(m['A']/m['D']),check=loss(m['C']/m['D'])))
 l.save('apertures.csv',ap)
 l.save('five.csv',rows)
 out=[]
 for label,subset in [('all',parts),('red',parts[:2]),('green',parts[2:])]+[('omit '+rows[i]['event'],parts[:i]+parts[i+1:]) for i in range(len(parts))]:
  record=dict(selection=label,fixed=amplitude(subset),**l.collect(subset))
  print(record)
  out.append(record)
 l.save('pooled.csv',out)
if __name__=='__main__':
 assert [(r['event'],r['expid']) for r in picks]==[(r['event'],r['expid']) for r in read('sources.csv')]
 frames=[l.frame(r) for r in read('sources.csv')]
 all_parts(frames)
 l.main()
 perturb.stress()
