"""Test a fixed timing model on barycentric, normalized Gaia DR4 Ca triplet spectra. No pipeline epoch velocity is implied."""
from pathlib import Path
import csv,sys
import numpy as np
from astropy.time import Time
sys.path.insert(0,'../spectra')
import velocity as v
WAVE=846+np.arange(961)*.025
LAM=np.array([850.04,854.44,866.45])
WEIGHTS=np.array([.5,1,.8])
SPEED=299792.458
def inp(label='A',broad=False):
 data=sorted(list(csv.DictReader(open('inputs/'+label+'-EPOCH_SPECTRUM_RVS.csv'))),key=lambda r:float(r['obs_time_rv']))
 assert len(set(z['transit_id'] for z in data))==len(data)
 assert set(x['source_id'] for x in data)=={'3122969475108587520' if label=='A' else '3122969475108584320'}
 flux=np.array([np.fromstring(z['flux'].strip('()'),sep=',') for z in data])
 mask=np.any(abs(WAVE[:,None]-LAM)<1,axis=1)
 frac=np.isfinite(flux[:,mask]).mean(axis=1)
 ok=(frac>=.80)&np.array([int(z['combined_ccds'])>=2 and z['is_contaminated']=='false' for z in data])
 if not broad: ok &= np.array([int(r['deblended_ccds'])==0 for r in data])
 ids=np.array([z['transit_id'] for z in data])
 t=Time(2455197.5,np.array([float(z['obs_time_rv']) for z in data]),format='jd',scale='tcb').tdb.jd-2457000
 return t[ok],flux[ok],ids[ok]
def scale(frames):
 x=np.nanmedian(frames,axis=1,keepdims=True)
 return 1.4826*np.nanmedian(abs(frames-x),axis=1)
def model(t):
 return v.relative_rv(t)[1]/v.K[1]
def line_data(flux,width):
 noise=scale(flux)
 assert np.min(noise)>0
 # Median continuum within one nm of each rest wavelength. Include full wings in the translation to a trial velocity.
 velocities=np.arange(-505,506,1.)
 out=[]
 for lam,weight in zip(LAM,WEIGHTS):
  a=abs(WAVE-lam)<1.72
  wave=WAVE[a]
  f=flux[:,a]
  level=np.nanmedian(f[:,abs(wave-lam)<1],1)
  absorption=np.clip(level[:,None]-f,-5*noise[:,None],5*noise[:,None])
  term=weight*np.exp(-.5*((SPEED*np.log(wave[None,:]/lam)-velocities[:,None])/width)**2)
  den=1/noise[:,None]**2
  num=(np.nan_to_num(absorption)*den)@term.T
  var=(np.isfinite(absorption)*den)@(term**2).T
  out.append([num,var])
 return np.array(out)
def sn(x):
 a,b=np.sum(x,axis=0)
 return a,b
G=np.arange(-200,201,5)
K=np.arange(-150,151,5)
def grid(ab,g):
 n,d=ab
 num=np.zeros((len(K),len(G)));den=num.copy()
 for i,x in enumerate(g):
  u=K*x+505
  ind=np.floor(u).astype(int)
  q=(u-ind)[:,None]
  j=ind[:,None]+G
  num+=n[i,j]*(1-q)+n[i,j+1]*q
  den+=d[i,j]*(1-q)+d[i,j+1]*q
 return num/np.sqrt(np.maximum(den,1.e-8)),num/np.maximum(den,1.e-8)
def fit(ab,g):
 z,b=grid(ab,g)
 i,j=np.unravel_index(z.argmax(),z.shape)
 a=np.argmax(z[len(K)//2])
 null=z[len(K)//2,a]
 return dict(shift=int(G[j]),K=int(K[i]),amp=round(float(b[i,j]),5),score=round(float(z[i,j]),5),null_shift=int(G[a]),null=round(float(null),5),delta=round(float(max(z[i,j],0)**2-max(null,0)**2),5))
def store(name,rows):
 with open(name+'.csv','w') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def stats(label='A'):
 selected=[]
 for broad in [False,True]:
  t,flux,ids=inp(label,broad)
  g=model(t);noise=scale(flux)
  print(label,broad,len(g),'g',np.round(np.percentile(g,[0,10,50,90,100]),2),'sigma',np.round(np.percentile(noise,[0,50,100]),2))
  for width in (20,12,35):
   ld=line_data(flux,width)
   sets={'triplet':ld}
   if width==20 and not broad:
    for j in range(3):sets[str(LAM[j])]=ld[j:j+1]
   for name,a in sets.items():
    row=dict(star=label,broad=broad,width=width,lines=name,**fit(sn(a),g))
    selected.append(row);print(row,flush=True)
 store(label+'-fits',selected)
if __name__=='__main__':stats(sys.argv[1] if len(sys.argv)>1 else 'A')
