"""Check all 92 primary apertures by independent disk and pixel quadrature."""
from pathlib import Path
import numpy as np, csv, sys
from scipy.integrate import quad
from scipy.special import erf
from astropy.io import fits
from astropy.wcs import WCS
from measure import ICRS
from statistics import median
raw = Path(sys.argv[1])
results = Path(sys.argv[2])
def read(p):
    return list(csv.DictReader(open(p)))

r = 2.5

def area(x,y):
    def width(u):
        half=(max(0,r*r-u*u))**.5
        return max(0,min(y+.5,half)-max(y-.5,-half))
    points=[a*(max(r*r-v*v,0))**.5 for v in (y-.5,y+.5) for a in (1,-1)]
    points+=[-r,r]
    return quad(width,x-.5,x+.5,points=points,epsabs=1e-10)[0]

def calc(i,f):
    a,h = fits.getdata(raw/(f+'_int.fits'),header=True)
    h['RADESYS'] = h.pop('RADECSYS',h.get('RADESYS','FK5'))
    w = WCS(h)
    p = ICRS[i]
    x,y = p.to_pixel(w,origin=0,mode='all')
    sky = median([float(a[j,k]) for j,k in np.ndindex(a.shape) if 5<=np.hypot(j-y,k-x)<8 and np.isfinite(a[j,k])])
    amt=area_sum=pmass=allp=0.
    g=lambda t:.5*(erf((t+.5)/(.95*2**.5))-erf((t-.5)/(.95*2**.5)))
    for j in range(round(float(y))-3,round(float(y))+4):
        for k in range(round(float(x))-3,round(float(x))+4):
            d=area(k-x,j-y)
            area_sum+=d
            allp+=d*g(j-y)*g(k-x)
            if np.isfinite(a[j,k]):
                pmass+=d*g(j-y)*g(k-x)
                amt+=(float(a[j,k])-sky)*d
    assert abs(area_sum-np.pi*r*r)<1e-8
    return h['MAGZP']-2.5*np.log10(amt*allp/pmass) if pmass/allp>=.9 else None

data={}
errors=[]
for row in read(results/'photometry.csv'):
    key=(row['frame'],row['star'])
    m=calc('ABCD'.index(row['star']),row['frame'])
    assert (m is None)==(not row['ap25'])
    data[key]=m
    if m is not None:
        errors.append(abs(m-float(row['ap25'])))
assert len(data)==92 and max(errors)<.001
print('Exact quadrature. Compared',len(data), 'points, valid',len(errors),'max discrepancy',max(errors))
for rec in read(results/'differences.csv'):
    if rec['method']!='ap25': continue
    star=rec['star']
    rows=read(Path(__file__).with_name('frames.csv'))
    visit=next(x['visit'] for x in rows if x['frame']==rec['frame'])
    def value(f):
        a=data[f,star[0]]
        b=data[f,star[-1]] if '-' in star else 0.
        return a-b if None not in (a,b) else None
    c=[value(x['frame']) for x in rows if x['visit']==visit and x['role']=='off']
    c=[x for x in c if x is not None]
    assert len(c)==int(rec['n'])
    if len(c)>=3:
        dm=value(rec['frame'])-median(c)
        assert abs(dm-float(rec['delta_mag']))<.001
        if star=='A':print(rec['frame'],star,'dm=',dm,'fraction',1-10**(-.4*dm))
    else:assert rec['delta_mag']==''
