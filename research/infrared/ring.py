"""Exploratory same-radius control apertures around the bright neighbor B."""
from pathlib import Path
import sys
import numpy as np
from astropy import units as u
from measure import inputs,read,write,fraction,normal,FK_COORD


def flux(frame,sky):
    a,m,h,w,xy=frame
    x,y=w.all_world2pix(sky.ra.deg,sky.dec.deg,0)
    y0,x0=round(float(y)),round(float(x))
    where=np.s_[y0-8:y0+9,x0-8:x0+9]
    dy,dx=np.indices(a.shape,dtype=float)[:,where[0],where[1]]
    dx-=x
    dy-=y
    r=np.hypot(dx,dy)
    value=a[where]
    good=np.isfinite(value)&(m[where]==0)
    wt=fraction(dx,dy,25/10)
    g=normal(dx)*normal(dy)
    coverage=np.sum((wt*g)[good])/np.sum(wt*g)
    if coverage<.9:
        return np.nan
    annulus=(r>=5)&(r<8)&good
    if annulus.sum()<50:
        return np.nan
    sky=np.median(value[annulus])
    return float(np.sum(((value-sky)*wt)[good])/coverage*10**(.4*(20.7621-h['MAGZP'])))

def main(folder,out):
    results=[]
    rows=inputs()
    a,b=FK_COORD[:2]
    theta,sep=b.position_angle(a),b.separation(a)
    apertures=[b.directional_offset_by(theta+k*u.deg,sep) for k in range(0,360,30)]
    for e in [r for r in rows if r['role']!='off']:
        event=read(folder,e)
        off=[read(folder,r) for r in rows if r['visit']==e['visit'] and r['role']=='off']
        for i,p in enumerate(apertures):
            x=flux(event,p)
            c=np.array([flux(f,p) for f in off])
            c=c[np.isfinite(c)]
            loss=float(np.median(c)-x) if len(c)>=3 else float('nan')
            results.append(dict(frame=e['frame'],offset_deg=30*i,n=len(c),
                                event_usable=int(np.isfinite(x)),loss_dn=loss))
    out.mkdir(parents=True,exist_ok=True)
    write(out/'ring.csv',results)


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
