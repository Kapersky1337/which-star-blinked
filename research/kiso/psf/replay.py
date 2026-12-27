"""Reproduce the Kiso profile check locally from the parent analysis inputs."""
from argparse import ArgumentParser
from pathlib import Path
import csv
import hashlib

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, maximum_filter
from scipy.optimize import least_squares
from scipy.spatial.distance import cdist
from scipy.stats import median_abs_deviation

HERE = Path(__file__).resolve().parent
METHODS = ('moffat', 'empirical', 'narrow', 'broad', 'unshifted', 'core', 'away', 'quadratic')
NIGHTS = ('2019-12-11', '2019-12-31', '2020-12-05')
R = 10
Y, X = np.mgrid[-R:R+1, -R:R+1]
T = np.hypot(X, Y)
BETA = 3.5


def table(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def mad(v):
    return float(median_abs_deviation(v, axis=None, scale='normal', nan_policy='omit'))


def stamp(a, x, y, n=R):
    xx, yy = round(float(x)), round(float(y))
    if min(xx, yy, a.shape[1]-1-xx, a.shape[0]-1-yy) < n:
        raise ValueError('Incomplete stamp')
    return a[yy-n:yy+n+1, xx-n:xx+n+1].astype(float)


def moffat(x, y, sx, sy, rho):
    u, v = x/sx, y/sy
    return (1 + (u*u + v*v - 2*rho*u*v)/(1-rho*rho))**(-BETA)


class Field:
    def __init__(self, source):
        gaia = table(source / 'gaia.csv')

        def col(key):
            return np.array([float(r[key]) if r[key] not in ('', 'null') else np.nan for r in gaia])

        self.ids = [r['source_id'] for r in gaia]
        ids = {r['label']:self.ids.index(r['Gaia_DR3_id']) for r in table(source / 'targets.csv')}
        self.a, self.b = ids['A'], ids['B']
        self.pos = np.column_stack([col('ra'), col('dec')])
        self.g = col('phot_g_mean_mag')
        self.color = col('bp_rp')
        self.pm = np.nan_to_num(np.column_stack([
            col('pmra') / np.cos(np.radians(col('dec'))), col('pmdec')
        ])) / 3600000
        flat = self.pos * [np.cos(np.radians(.7)), 1]
        self.sep = cdist(flat, flat) * 3600
        np.fill_diagonal(self.sep, np.inf)
        near = np.where(self.g[None,:] < self.g[:,None]+3, self.sep, np.inf).min(axis=1)
        keep = ((14 <= self.g) & (self.g <= 17.25) & (col('ruwe') < 1.4) &
                (near >= 8) & (self.sep[:,self.b] >= 15))
        keep[self.a] = False
        self.use = np.flatnonzero(keep)
        self.stars = [self.a, self.b, *self.use]
        self.label = {i:k for k,i in ids.items()}
        self.label.update({i:'g'+str(i) for i in self.use if i not in self.label})
        if len(self.use) != 16 or ids['C'] not in self.use or ids['D'] not in self.use:
            raise ValueError('Unexpected Gaia star selection')


class Unusable(Exception):
    pass


def train(a, xy):
    x,y = xy
    x0, y0 = max(12,round(x)-670), max(12,round(y)-670)
    x1, y1 = min(a.shape[1]-12,round(x)+670), min(a.shape[0]-12,round(y)+670)
    field = a[y0:y1, x0:x1]
    sky, rms = np.nanmedian(field), mad(field[::4,::4])
    peaks = (field > sky+25*rms) & (field < 19500) & (field == maximum_filter(field,size=13))
    ty, tx = np.where(peaks)
    tx, ty = tx+x0, ty+y0
    d = np.hypot(tx-x,ty-y)
    stars = []
    for j in np.argsort(d):
        if d[j] < 170:
            continue
        u,v = tx[j],ty[j]
        image = stamp(a,u,v)
        local = np.nanmedian(image[T>=8])
        signal = image-local
        peak = signal[R,R]
        good = np.isfinite(signal) & (T<=8)
        if good.sum()<160 or not 22*rms < peak < 19000 or np.max(signal[T>=7]) > .4*peak:
            continue

        def residual(z):
            dx,dy,sx,sy,rho,height,bg = z
            model = height*moffat(X-dx,Y-dy,sx,sy,rho) + bg
            return (model-signal/peak)[good]

        bounds = ([-2,-2,.6,.6,-.8,.65,-.2], [2,2,15,15,.8,1.8,.2])
        fit = least_squares(residual,[0,0,3.5,3.5,0,1,0],bounds=bounds,max_nfev=30)
        q = fit.x
        if (not fit.success or np.sqrt(np.mean(fit.fun**2))>.13 or
                max(q[2:4])>11 or min(q[2:4])<1.5):
            continue
        stars.append((u,v,*q,peak,local))
        if len(stars)==22:
            break
    if len(stars)<5:
        raise Unusable('insufficient PSF stars')
    shape = np.median(np.array(stars)[:,4:7],axis=0)
    samples = []
    for u,v,dx,dy,sx,sy,rho,height,bg,peak,local in stars:
        centered = map_coordinates(stamp(a,u,v,R+2), [Y+dy+R+2,X+dx+R+2],order=3)
        samples.append((centered-local-bg*peak)/(height*peak))
    return shape, np.median(samples,axis=0), len(stars)


def align(a, xy, field, shape):
    correction = []
    for x,y in xy[field.use]:
        image = stamp(a,x,y)
        sky = np.nanmedian(image[T>=8])
        peak = np.nanmax(image[T<3]) - sky
        if peak < 5*mad(image[T>=8]):
            continue
        dx,dy = X+round(x)-x,Y+round(y)-y

        def residual(v):
            model = v[0]*moffat(dx-v[1],dy-v[2],*shape)+v[3]
            return (image-sky-model)[T<5]

        bounds = ([0,-2,-2,-np.inf],[np.inf,2,2,np.inf])
        fit = least_squares(residual,[peak,0,0,0],bounds=bounds)
        if fit.success and np.hypot(*fit.x[1:3])<1.6:
            correction.append(fit.x[1:3])
    if len(correction)<4:
        raise Unusable('insufficient alignment stars')
    off = np.median(correction,axis=0)
    return off, len(correction), np.median(np.linalg.norm(np.array(correction)-off,axis=1))


def measure(a,xy,i,field,shape,template,method='moffat',probe=None):
    x,y = xy[i] if probe is None else probe
    image = stamp(a,x,y)
    dx,dy = X+round(x)-x,Y+round(y)-y
    radius = np.hypot(dx,dy)
    sky = np.nanmedian(image[radius>=8])
    rms = mad(image[radius>=8])
    inside = np.isfinite(image) & (radius<=8) & (image<26000)
    if method=='away' and i!=field.b:
        db = xy[field.b]-xy[i]
        inside &= (db[0]*dx+db[1]*dy)/np.hypot(*db)<1
    elif method=='core':
        inside &= radius<=5
    if inside.sum()<50:
        raise ValueError('Too few good pixels')
    basis = [np.ones_like(dx),dx,dy]
    if method=='quadratic':
        basis.extend([dx*dx,dx*dy,dy*dy])
    sx,sy,rho = shape
    k = {'narrow':.85, 'broad':1.15}.get(method,1)

    def profile(u,v):
        if method=='empirical':
            return map_coordinates(template,[dy-v+R,dx-u+R],order=3,mode='constant',cval=0)
        return moffat(dx-u,dy-v,sx*k,sy*k,rho)

    if probe is None:
        for j in np.flatnonzero((field.sep[i]<12) & (field.g<=20)):
            u,v = xy[j]-xy[i]
            if np.hypot(u,v)<=8.5:
                basis.append(profile(u,v))
    z = image[inside]-sky

    def solve(shift, full=False):
        design = np.stack([b[inside] for b in [*basis,profile(*shift)]],axis=1)
        inverse = np.linalg.pinv(design)
        coeff = inverse @ z
        model = design @ coeff
        if not full:
            return z-model
        # Illustrative shot noise for the average of twelve frames, plus measured local sky scatter.
        var = rms**2 + np.maximum(0,model)/(12*.23)
        err = np.sqrt(np.sum((inverse[-1]**2)*var))
        return coeff[-1],err

    shift = np.zeros(2)
    if method=='free':
        shift = least_squares(solve,shift,bounds=(-1.5,1.5)).x
    value,noise = solve(shift,True)
    return value, noise, np.hypot(*shift), np.nanmax(image[radius<=4])


def ring(a,xy,field,shape):
    # Exploratory check of local sky at the same separation from B as A.
    q = xy[field.a]-xy[field.b]
    angle = np.deg2rad(np.arange(0,360,20))
    c,s = np.cos(angle),np.sin(angle)
    points = xy[field.b]+np.column_stack([q[0]*c-q[1]*s,q[1]*c+q[0]*s])
    clean = cdist(points,xy[field.g<19]).min(axis=1)>7
    peaks = [measure(a,xy,field.a,field,shape,None,probe=point)[0] for point in points]
    return np.array(peaks),clean


def process(file, field, meta):
    a,h = fits.getdata(file,header=True)
    if not h['WCSVALID'] or h['TIMESYS']!='UTC' or int(h['DET_ID'])!=121:
        raise ValueError(f'Unexpected detector, WCS or time in {file.name}')
    if round(h['EXPTIME']/h['EXPTIME1'])!=12 or abs(h['GAIN']-.23)>.001:
        raise ValueError('Unexpected stack configuration')
    key = int(h['EXP_ID'])
    obs = meta[key]
    utc = Time(obs['utc'],scale='utc')
    if abs((utc-Time(h['UTC'],scale='utc')).sec-3)>.01:
        raise ValueError('Time mismatch')
    pos = field.pos+(utc.jyear-2016)*field.pm
    xy = WCS(h,fix=False).all_world2pix(pos,0)
    x,y = xy[field.a]
    record = dict(exp=key,utc=obs['utc'],x=x,y=y,deep_h=obs['deep'],shallow_h=obs['shallow'])
    if min(x,y,a.shape[0]-y,a.shape[1]-x)<11:
        return dict(**record,status='off detector'),None
    try:
        shape,template,count = train(a,xy[field.a])
        off,nc,scatter = align(a,xy,field,shape)
    except Unusable as exc:
        return dict(**record,status=str(exc)),None
    fx,fy = shape[:2]*2*np.sqrt(2**(1/BETA)-1)
    record.update(status='ok',n_psf=count,fwhm_x=fx,fwhm_y=fy,rho=shape[2],
                  n_align=nc,dx=off[0],dy=off[1],align_scatter=scatter)
    fit = {}
    for method in (*METHODS,'free'):
        pos = xy if method=='unshifted' else xy+off
        fit[method] = np.array([measure(a,pos,i,field,shape,template,method) for i in field.stars])
    record.update(A_offset=fit['free'][0,2],A_max=fit['moffat'][0,3],B_max=fit['moffat'][1,3])
    if obs['utc'][:10] in NIGHTS:
        fit['ring'] = ring(a,xy+off,field,shape)
    return record,fit


def report(field,meta,measurements):
    results,epochs,controls,rings = [],[],[],[]
    labels = [field.label[i] for i in field.stars]
    col = field.color[field.stars]
    g = field.g[field.stars]
    for night in NIGHTS:
        ns = sorted(n for n in measurements if meta[n]['utc'][:10]==night)
        refs = [n for n in measurements if abs(n-ns[0])<50000 and
                min(abs(float(meta[n][k])) for k in ('deep','shallow'))>7.2]
        if len(ns)<2 or len(refs)<3:
            raise ValueError('Missing event or baseline')
        for method in (*METHODS,'free'):
            arr = np.stack([measurements[n][method] for n in ns+refs])
            flux = arr[:,:,0]
            mags = -2.5*np.log10(np.where(flux>0,flux,np.nan))
            values = mags[:len(ns)]
            base = mags[len(ns):]
            errors = 2.5/np.log(10)*arr[:len(ns),:,1]/flux[:len(ns)]
            valid = np.all(np.isfinite(values[[0,-1]]),axis=0)
            valid[:2] = False
            delta = values-values[0]
            changes = delta[-1,valid]
            count = len(changes)
            if count<5:
                raise ValueError('Insufficient controls')
            omit = np.array([np.median(np.delete(changes,j)) for j in range(count)])
            control = changes-omit
            dm = delta[:,0]-np.nanmedian(delta[:,valid],axis=1)
            e_target = np.hypot(errors[0,0],errors[-1,0])
            e_zero = 1.253*mad(changes)/np.sqrt(count)
            normalized = mags-np.nanmedian(base,axis=0)
            series = normalized[:,0]-np.nanmedian(normalized[:,valid],axis=1)
            half = min(len(ns)//2,2)
            edge = np.mean(series[len(ns)-half:len(ns)]) - np.mean(series[:half])
            same_color = valid & (np.abs(col-col[0])<.3)
            bright = valid & (g<16.5)
            results.append(dict(night=night,method=method,n_exp=len(ns),n_ctrl=count,
                last_minus_first_mag=dm[-1],percent_change=100*(10**(-.4*dm[-1])-1),
                via_C=delta[-1,0]-delta[-1,labels.index('C')],
                via_D=delta[-1,0]-delta[-1,labels.index('D')],
                via_color=delta[-1,0]-np.median(delta[-1,same_color]),
                via_bright=delta[-1,0]-np.median(delta[-1,bright]),
                omit_min=delta[-1,0]-max(omit),omit_max=delta[-1,0]-min(omit),
                control_mad=mad(control),control_sd=np.std(control,ddof=1),
                control_ge=int(np.sum(abs(control)>=abs(dm[-1]))),
                target_err=e_target,zero_err=e_zero,approx_err=np.hypot(e_target,e_zero),
                n_ref=len(refs),ref_sd=np.std(series[len(ns):],ddof=1),edge_mag=edge))
            if method in ('moffat','empirical'):
                for j,n in enumerate(ns):
                    epochs.append(dict(night=night,exp=n,utc=meta[n]['utc'],method=method,
                        from_first_mag=dm[j],from_off_mag=series[j],target_err=errors[j,0]))
            if method!='moffat':
                continue
            for j,i in enumerate(field.stars):
                keep = valid.copy()
                keep[j] = False
                controls.append(dict(night=night,star=field.label[i],source_id=field.ids[i],
                    G=g[j],bp_rp=col[j],change_mag=delta[-1,j]-np.median(delta[-1,keep]),
                    target_err=np.hypot(errors[0,j],errors[-1,j])))
            first,clear1 = measurements[ns[0]]['ring']
            last,clear2 = measurements[ns[-1]]['ring']
            scale = np.median(flux[len(ns)-1,valid]/flux[0,valid])
            change = (last/scale-first)/first[0]
            for j,v in enumerate(change):
                rings.append(dict(night=night,angle_deg=j*20,clear=int(clear1[j] and clear2[j]),
                                  flux_change_in_A_units=v))
    return dict(summary=results,epochs=epochs,controls=controls,ring=rings)


def run(source):
    field = Field(source)
    meta = {int(r['exp']):r for r in table(source/'frames.csv')}
    observations = {}
    quality = []
    for file in sorted((source/'raw').glob('*.fits')):
        if int(file.stem[13:21]) not in meta:
            continue
        record,fit = process(file,field,meta)
        n = record['exp']
        if n in {r['exp'] for r in quality}:
            raise ValueError('Duplicate input exposure')
        quality.append(record)
        if fit is not None:
            observations[n] = fit
    if len(quality)!=26:
        raise ValueError('Run the main Kiso replay first. Expected 26 FITS stacks.')
    return dict(quality=quality,**report(field,meta,observations))


def emit(folder,results):
    folder.mkdir(exist_ok=True,parents=True)
    for name,rows in results.items():
        fields = list(dict.fromkeys(k for r in rows for k in r))
        with (folder/f'{name}.csv').open('w',newline='') as fp:
            out = csv.DictWriter(fp,fieldnames=fields,lineterminator='\n')
            out.writeheader()
            for row in rows:
                out.writerow({k:round(float(v),6) if isinstance(v,(float,np.floating)) else v
                              for k,v in row.items()})


def check(results):
    for name,rows in results.items():
        expected = table(HERE/f'{name}.csv')
        if len(rows)!=len(expected):
            raise ValueError(f'Row count changed for {name}')
        for j,(row,expect) in enumerate(zip(rows,expected)):
            if set(row)!={k for k,v in expect.items() if v!=''}:
                raise ValueError(f'Columns changed in {name} row {j}')
            for k,v in row.items():
                if isinstance(v,(float,np.floating)):
                    ok = np.isclose(v,float(expect[k]),atol=.0001,rtol=.00001,equal_nan=True)
                else:
                    ok = str(v)==expect[k]
                if not ok:
                    raise ValueError(f'{name} row {j} {k} changed from {expect[k]} to {v}')
        print('Verified',name,len(rows),'rows')


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=HERE.parent,help='Kiso directory containing raw/ and CSV inputs')
    parser.add_argument('--out',type=Path,help='Optional new output directory')
    args = parser.parse_args()
    if hashlib.sha256((HERE/'plan.md').read_bytes()).hexdigest()!=(HERE/'recorded.txt').read_text().splitlines()[1].split()[0]:
        raise ValueError('Plan digest changed')
    results = run(args.source)
    if args.out:
        if args.out.resolve()==HERE:
            raise ValueError('Choose a different directory from the released results')
        emit(args.out,results)
    check(results)
