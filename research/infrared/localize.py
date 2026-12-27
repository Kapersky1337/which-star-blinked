"""Diagnostic signed differences. No interpolation across flagged pixels."""
from pathlib import Path
import sys
import json
import warnings

import numpy as np
from scipy.ndimage import map_coordinates

from measure import POS, STARS, NAN, inputs, read, write

STEP = .25
SCALE = 2.75
NORTH, EAST = np.mgrid[-4:4.01:STEP,-4:4.01:STEP]
RADIUS = np.hypot(EAST,NORTH)
DISC = RADIUS<=2.5


def stamp(frame,i):
    a,m,h,w,xy = frame
    x,y = xy[i]
    yy,xx = np.indices(a.shape)
    r = np.hypot(xx-x,yy-y)
    ok = (m==0)&np.isfinite(a)
    sky = np.median(a[(r>=5)&(r<8)&ok])
    ra,dec = POS[i]
    grid = np.column_stack((ra+EAST.ravel()*SCALE/3600/np.cos(np.radians(dec)),
                            dec+NORTH.ravel()*SCALE/3600))
    pix = w.all_world2pix(grid,0)
    # All four interpolation contributors must have zero mask and finite intensity.
    signal = np.where(ok,a-sky,np.nan) * 10**(.4*(20.7621-h['MAGZP']))
    return map_coordinates(signal,pix.T[::-1],order=1,cval=np.nan).reshape(EAST.shape)


def compare(event,baseline):
    stack = np.stack(baseline)
    count = np.isfinite(stack).sum(axis=0)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='All-NaN slice encountered',category=RuntimeWarning)
        template = np.nanmedian(stack,axis=0)
    # Use identical supported sky areas in reference and event.
    valid = (count>=3) & np.isfinite(event)
    diff = np.where(valid,template-event,np.nan)
    core = valid & DISC
    if not core.any():
        return None
    signal = np.where(core,np.maximum(0,diff),0)
    positive = signal.sum()
    denom = template[core].sum()
    peak = np.nanargmax(diff)
    # Save only normalized differences. First row is north, first column is east.
    values = (diff / np.nanmax(template))[::-1,::-1]
    grid = [[round(float(x),5) if np.isfinite(x) else None for x in line] for line in values]
    return dict(n_ref=len(stack),support=float(core.sum()/DISC.sum()),
                common_loss=float(diff[core].sum()/denom) if denom>0 else NAN,
                east_arcsec=float((signal*EAST).sum()*SCALE/positive) if positive else NAN,
                north_arcsec=float((signal*NORTH).sum()*SCALE/positive) if positive else NAN,
                peak_east_arcsec=float(EAST.flat[peak]*SCALE),
                peak_north_arcsec=float(NORTH.flat[peak]*SCALE)),grid


def main(folder,out):
    rows = inputs()
    records=[]
    product = dict(grid_arcsec=STEP*SCALE,north='up',east='left',
                   value='(median off minus event) / peak median off, per star',maps=[])
    for e in (r for r in rows if r['role']!='off'):
        event = read(folder,e)
        off = [read(folder,r) for r in rows if r['visit']==e['visit'] and r['role']=='off']
        for j,star in enumerate(STARS):
            item = compare(stamp(event,j),[stamp(f,j) for f in off])
            if item is None:
                raise ValueError('No coverage for '+star+' '+e['frame'])
            statistics,grid = item
            records.append(dict(frame=e['frame'],star=star,**statistics))
            if j<2:
                product['maps'].append(dict(frame=e['frame'],star=star,grid=grid))
    out.mkdir(parents=True,exist_ok=True)
    write(out/'registered.csv',records)
    (out/'grids.json').write_text(json.dumps(product,separators=(',',':'),allow_nan=False)+'\n')


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
