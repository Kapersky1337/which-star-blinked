"""Relative W1 photometry at four fixed positions on 23 single exposures."""
import csv
from hashlib import sha256
from pathlib import Path
import sys

from astropy.coordinates import EarthLocation, FK5, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
import astropy.units as u
import numpy as np
from scipy.special import ndtr

from fetch import FRAMES

iers.conf.auto_download = False
iers.conf.auto_max_age = None
STARS = 'ABCD'
ICRS = SkyCoord(
    [92.03011652485442,92.03571669071134,92.01692360149984,92.0568070749922],
    [0.703440109781399,0.7104271061354727,0.693595088565117,0.6956591794351316],
    unit='deg')
FK_COORD = ICRS.transform_to(FK5(equinox='J2000'))
POS = np.column_stack([FK_COORD.ra.deg,FK_COORD.dec.deg])
METHODS = ['ap25','ap15','ap20','ap35','sky46','awayB','zero_mask','pristine','fit','core']
NAN = float('nan')


def write(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for r in rows:
            writer.writerow({k:(round(v,6) if np.isfinite(v) else '') if isinstance(v,float)
                             else v for k,v in r.items()})


def inputs():
    with FRAMES.open() as src:
        rows = list(csv.DictReader(src))
    if len({r['frame'] for r in rows}) != len(rows) or len(rows) != 23:
        raise ValueError('Unexpected frame list')
    return rows


def read(folder, r):
    frame = r['frame']
    scan, n = frame.split('_')
    a, h = fits.getdata(folder/f'{frame}_int.fits',header=True)
    m, mh = fits.getdata(folder/f'{frame}_msk.fits',header=True)
    for header, kind in ((h,'intensity image frame'),(mh,'bit-mask image')):
        if (header['SCAN'],header['FRNUM'],header['BAND'],header['FILETYPE']) != (scan,int(n),1,kind):
            raise ValueError(f'Unexpected frame or band for {frame}')
    if a.shape != m.shape or h['BUNIT']!='DN' or h['MJD_OBS']!=mh['MJD_OBS']:
        raise ValueError(f'Mask or units mismatch on {frame}')
    for header in (h,mh):
        header['RADESYS'] = header.pop('RADECSYS',header.get('RADESYS','FK5'))
        if header['RADESYS']!='FK5' or header['EQUINOX']!=2000 or 'SIP' not in header['CTYPE1']:
            raise ValueError(f'Unexpected astrometry on {frame}')
    w = WCS(h,fix=False)
    xy = w.all_world2pix(POS,0)
    if np.max(abs(WCS(mh,fix=False).all_world2pix(POS,0)-xy))>1e-4:
        raise ValueError(f'Misaligned mask on {frame}')
    return a.astype(float),m,h,w,xy


def times(rows, mjd):
    t = Time(mjd,format='mjd',scale='utc',location=EarthLocation.from_geocentric(0,0,0,unit='m'))-.57*u.s
    b = (t.tdb+t.light_travel_time(ICRS[0],kind='barycentric')).jd-2457000.
    delta = b[:,None]-np.array([1483.80941343,1486.45488281])
    phase = delta-20.15665269*np.rint(delta/20.15665269)
    for row, btjd, pair in zip(rows,b,phase):
        j = np.argmin(abs(pair))
        role = ('shallow','deep')[j] if abs(pair[j])<=.0847 else 'off' if abs(pair[j])>=.18 else 'guard'
        if abs(btjd-float(row['btjd']))*86400>.1 or role!=row['role'] or abs(pair[j]*24-float(row['offset_hours']))>.0001:
            raise ValueError('Timing mismatch on '+row['frame'])


def fraction(dx,dy,radius):
    # Only boundary pixels need fine integration.
    d = np.hypot(dx,dy)
    weight = (d < radius).astype(float)
    partial = np.abs(d-radius)<=np.sqrt(.5)
    q = (np.arange(32)+.5)/32-.5
    rr = (dx[partial,None,None]+q[None,:])**2 + (dy[partial,None,None]+q[:,None])**2
    weight[partial] = np.mean(rr<=radius**2,axis=(1,2))
    return weight


def normal(d):
    return ndtr((d+.5)/.95)-ndtr((d-.5)/.95)


def magnitude(flux,zp):
    return float(zp-2.5*np.log10(flux)) if flux>0 else NAN


def measure(a,m,h,xy,i):
    x,y = xy[i]
    edge = min(x+.5,y+.5,a.shape[1]-.5-x,a.shape[0]-.5-y)
    if edge<8:
        raise ValueError('Insufficient sky coverage')
    sel = np.s_[round(y)-8:round(y)+9,round(x)-8:round(x)+9]
    value, mask = a[sel],m[sel]
    dy,dx = np.indices(a.shape,dtype=float)[:,sel[0],sel[1]]
    dx -= x
    dy -= y
    rad = np.hypot(dx,dy)
    ok = np.isfinite(value)
    strict = ok & (mask==0)
    weights = {n:fraction(dx,dy,n/10) for n in (15,20,25,35)}
    psf = normal(dx)*normal(dy)
    zp = h['MAGZP']
    sky = (rad>=5)&(rad<8)
    db = xy[1]-xy[i]
    away = sky & ((dx*db[0]+dy*db[1])<=0)
    def aperture(n=25,annulus=sky,valid=ok,clean=False):
        wt = weights[n]
        missing = float((wt*psf)[~valid].sum()/(wt*psf).sum())
        if missing>.1 or (clean and np.any((wt>0) & ~valid)) or np.count_nonzero(valid & annulus)<50:
            return NAN
        background = np.median(value[annulus & valid])
        flux = np.sum(wt[valid]*(value[valid]-background))/(1-missing)
        return magnitude(flux,zp)
    # Linear integrated Gaussian with a free amplitude and local tilted sky.
    chosen = strict & (rad<=4)
    model = np.stack([psf,np.ones_like(dx),dx,dy],axis=-1)
    amp = np.linalg.lstsq(model[chosen],value[chosen],rcond=None)[0][0]
    inside = weights[25]>0
    missing = float((weights[25]*psf)[~ok].sum()/(weights[25]*psf).sum())
    # Small central disk. Use only frames with unflagged pixels in that disk.
    core = rad<=1.35
    total = np.sum(value[core]-np.median(value[sky&strict]))/psf[core].sum() if strict[core].all() else NAN
    return dict(x=float(x),y=float(y),edge_pix=float(edge),ap_flags=hex(int(np.bitwise_or.reduce(mask[inside]))),
                holes=int(np.sum(inside & ~ok)),missing_fraction=missing,
                ap25=aperture(),ap15=aperture(15),ap20=aperture(20),ap35=aperture(35),
                sky46=aperture(annulus=(rad>=4)&(rad<6)),awayB=aperture(annulus=away) if i==0 else NAN,
                zero_mask=aperture(valid=strict),pristine=aperture(valid=strict,clean=True),
                fit=magnitude(amp,zp),core=magnitude(total,zp))


def compare(data):
    out = []
    for target in [r for r in data if r['role']!='off']:
        controls = [v for v in data if v['visit']==target['visit'] and v['role']=='off']
        for method in METHODS:
            for star in ('A','B','C','D','A-B','A-C','A-D'):
                if method=='awayB' and star!='A':
                    continue
                def metric(row):
                    return row[star[0]][method]-(row[star[-1]][method] if '-' in star else 0.)
                t = metric(target)
                c = np.array([metric(row) for row in controls])
                c = c[np.isfinite(c)]
                n = len(c)
                valid = n>=3 and np.isfinite(t)
                dm = t-np.median(c) if valid else NAN
                loo = [t-np.median(np.delete(c,j)) for j in range(n)] if valid and n>=4 else [NAN]
                out.append(dict(frame=target['frame'],method=method,star=star,n=n,event_usable=int(np.isfinite(t)),
                            delta_mag=float(dm),fraction_lost=float(1-10**(-.4*dm)),off_sd_mag=float(np.std(c,ddof=1)) if n>=3 else NAN,
                            event_minus_faintest_off_mag=float(t-c.max()) if valid else NAN,
                            omit_one_min_mag=float(min(loo)),omit_one_max_mag=float(max(loo))))
    return out


def main(folder,out):
    rows = inputs()
    dates, results, hashes = [], [], []
    for r in rows:
        a,m,h,w,xy = read(folder,r)
        dates.append(h['MJD_OBS'])
        hashes.append(dict(frame=r['frame'],int_pixels=sha256(a.astype('>f4').tobytes()).hexdigest(),
                           mask_pixels=sha256(m.astype('>i4').tobytes()).hexdigest()))
        for i, label in enumerate(STARS):
            result = measure(a,m,h,xy,i)
            r[label] = result
            results.append(dict(frame=r['frame'],star=label,**result))
    times(rows,dates)
    out.mkdir(parents=True,exist_ok=True)
    write(out/'pixels.csv',hashes)
    write(out/'photometry.csv',results)
    write(out/'differences.csv',compare(rows))


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
