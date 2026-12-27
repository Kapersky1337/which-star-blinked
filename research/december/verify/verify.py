"""Private freeze, then public replay of two predicted S111 events. Run in this folder."""
import argparse, csv, hashlib, io, zipfile
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import median_abs_deviation
from astropy.io import fits
from astropy.wcs import WCS

URL = 'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=92.0301168&dec=0.703441&y=13&x=13&units=px&sector=111'
CENTERS = np.array([1483.80941343,1486.45488281]) + 144 * 20.15665269
SOURCE = [[92.0301168,.703441],[92.035717639,.7104279708]]
Y,X = np.mgrid[:13,:13]
APER = (abs(X-6)<=1) & (abs(Y-7)<=1)
CORE = (X>=6)&(X<=7)&(Y>=6)&(Y<=7)
BOX = (X>=3)&(X<=8)&(Y>=4)&(Y<=8)
BORDER = np.maximum(abs(Y-6),abs(X-6))>=5

def archive(raw):
    if raw[:2]==b'PK':
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            files=[n for n in z.namelist() if n.lower().endswith('.fits') and 's0111-1-4' in n]
            if len(files)!=1: raise ValueError('Expected a single Sector 111 camera 1 CCD 4 cutout')
            raw=z.read(files[0])
    with fits.open(io.BytesIO(raw)) as ff:
        h=ff[0].header
        for k,v in dict(SECTOR=111,CAMERA=1,CCD=4,TELESCOP='TESS',BJDREFI=2457000,TIMESYS='TDB',TIMEREF='SOLARSYSTEM').items():
            if h[k]!=v: raise ValueError(f'Wrong {k} in FITS')
        p=ff[1].header
        if not np.isclose(p['TIMEDEL']*86400,200,atol=.001) or p['TUNIT5']!='e-/s':
            raise ValueError('Unexpected sampling or units')
        offset=np.array([581-p['1CRV5P'],882-p['2CRV5P']],int)
        a=ff[1].data
        t=a['TIME']
        ok=np.min(abs(t[:,None]-CENTERS),axis=1)<.55
        xy=WCS(ff[2].header).all_world2pix(SOURCE,0)-offset
        x,y=offset
        if (offset<0).any() or x+13>a['FLUX'].shape[2] or y+13>a['FLUX'].shape[1]:
            raise ValueError('Changed cutout origin. Supply a larger 17 x 17 TESScut ZIP with --fits.')
        return dict(time=t[ok].astype('<f8'), quality=a['QUALITY'][ok].astype('<i4'),
                    frame=np.array([s[:32] for s in a['FFI_FILE'][ok]],dtype='<S32'),
                    flux=a['FLUX'][ok,y:y+13,x:x+13].astype('<f4'),xy=xy.astype('<f8'))

def same_pixels(a,b):
    # TESScut stamps have CADENCENO=0, compare the actual exposure names and times.
    # Archive headers or WCS may change as the sector fills in.
    if not np.array_equal(a['frame'],b['frame']): raise ValueError('FFI IDs differ')
    if not np.allclose(a['time'],b['time'],atol=.01/86400,rtol=0): raise ValueError('Timing differs by >0.01 s')
    if not np.array_equal(a['quality'],b['quality']): raise ValueError('Flags changed')
    if not np.array_equal(a['flux'],b['flux'],equal_nan=True): raise ValueError('Science pixels changed')
    print('Matched frozen times, quality, frame IDs and fluxes. WCS offsets in pixels',b['xy']-a['xy'])

def diff(t,b,xy,c):
    x=t-c
    l=(-.36<=x)&(x<=-.18)
    r=(.18<=x)&(x<=.36)
    interior=abs(x)<=.0847
    m1,m2=np.median(x[l]),np.median(x[r])
    left,right=np.median(b[l],0),np.median(b[r],0)
    dc=(right-left)/(m2-m1)
    avg=left-m1*dc
    pred=avg+x[interior,None,None]*dc
    dim=(pred-b[interior]).mean(0)
    weight=np.maximum(dim,0)*BOX
    loc=np.array([(X*weight).sum(),(Y*weight).sum()])/weight.sum()
    dA,dB=np.linalg.norm(xy-loc,axis=1)
    loss=dim[APER].sum()
    base=pred[:,APER].sum(1).mean()
    return dict(center=c,n_left=sum(l),n_in=sum(interior),n_right=sum(r),loss=loss,
                baseline=base,ppt=1000*loss/base,col=loc[0],row=loc[1],dA=dA,dB=dB,
                negative=-np.minimum(dim[BOX],0).sum(),positive=weight.sum()),dim

def fit(t,b,c,mask,width,method):
    take=abs(t-c)<width
    x=(t[take]-c)*24
    v=b[take][:,mask].sum(1)
    y=np.median(v)-v
    s=median_abs_deviation(y[abs(x)>3.3],scale='normal')
    def residual(p):
        level,slope,mid,w,dep,shape=p
        return (level+slope*x+dep*np.exp(-.5*abs((x-mid)/w)**shape)-y)/s
    m=np.median(y[abs(x)<.5])
    p=least_squares(residual,[0,0,0,1,max(m,3.),2.2],bounds=([-100,-20,-.65,.25,0,1.01],[100,20,.65,2.,200,6]),loss=method)
    if not p.success:raise RuntimeError('Fit failed')
    return p.x[2]*60

def save(name,rows):
    with open(name+'.csv','w',newline='') as out:
        writer=csv.DictWriter(out,list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--fits',type=Path,help='Check a local TESScut FITS or ZIP against the snapshot.')
    mode.add_argument('--download',action='store_true',help='Compare against a fresh public 13 x 13 cutout.')
    args=parser.parse_args()
    assert hashlib.sha256(Path('unopened.txt').read_bytes()).hexdigest()==Path('frozen.sha256').read_text().split()[0]
    ref=dict(np.load('windows.npz',allow_pickle=False))
    if args.download:
        import requests
        result=requests.get(URL,timeout=180)
        result.raise_for_status()
        same_pixels(ref,archive(result.content))
    elif args.fits:
        same_pixels(ref,archive(args.fits.read_bytes()))
    sel=(ref['quality']==0)&np.isfinite(ref['flux']).all(axis=(1,2))
    t=ref['time'][sel]
    z=ref['flux'][sel].astype('float64')
    b=z-np.median(z[:,BORDER],1)[:,None,None]
    rows=[];offsets=[]
    for n,c in zip(['shallow','deep'],CENTERS):
        row,image=diff(t,b,ref['xy'],c)
        row['event']=n
        rows.append(row)
        np.savetxt(n+'-diff.csv',image,delimiter=',')
        print(n,round(row['ppt'],3),'ppt',round(row['dA'],3),'pixels from A',round(row['dB'],3),'from B')
        for k,mask in [('core',CORE),('fixed',APER),('right-3', (abs(X-7)<=1)&(abs(Y-7)<=1)),('wide',(abs(X-6)<=3)&(abs(Y-7)<=2))]:
            for ww in [.28,.36,.45,.52]:
                for m in ['linear','huber','soft_l1']:
                    v=fit(t,b,c,mask,ww,m)
                    offsets.append(dict(event=n,pixels=k,width_days=ww,method=m,minutes=round(v,4)))
    save('fixed',rows)
    save('offsets',offsets)
    assert [x['n_in'] for x in rows]==[61,60]
    assert np.allclose([x['loss'] for x in rows],[15.53209016,36.00061837],rtol=1.e-7)
    assert np.allclose([x['dA'] for x in rows],[.18088011,.19146896],atol=1.e-7)
if __name__=='__main__':main()
