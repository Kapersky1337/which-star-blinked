"""Convert timestamps, inspect all 24 fits, and audit the windows without radial velocity data."""
from pathlib import Path
import csv
import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
from astropy.utils import iers
from velocity import PERIOD, START, K, ROWS, OMEGA, ECC, M0, mean_anomaly, relative_rv

iers.conf.auto_download=False
iers.conf.auto_max_age=None
target=SkyCoord(92.030116525,.70344011,unit='deg')
earth=EarthLocation.from_geocentric(0.,0.,0.,unit='m')
def utc(day):
    tb=Time(2457000.,day,format='jd',scale='tdb',location=earth)
    t=tb
    for _ in range(3):
        t=tb-t.light_travel_time(target,kind='barycentric')
    assert np.max(abs((t.tdb+t.light_travel_time(target)-tb).sec)) < .001
    return t.utc
def bjd(t):
    return (t.tdb+t.light_travel_time(target,kind='barycentric')).jd-2457000.
def save(name,rows):
    with Path(name+'.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def stamp(t):
    return str(t.utc.isot)[:19]+'Z'
def transit(u):
    return START+145*PERIOD+(mean_anomaly(u)-M0)%(2*np.pi)*PERIOD/(2*np.pi)
k=ECC*np.cos(OMEGA)
events={'shallow':START+145*PERIOD,'periastron':transit(OMEGA),'high':transit(0),
        'deep':transit(np.pi/2),'zero':transit(np.arccos(-k)),'low':transit(np.pi)}
values={'K':K,'peak':K*(1+k),'opposite':K*(k-1),'ratio':(1+k)/(1-k)}
assert np.max(abs(np.diag(relative_rv(events['high']))-values['peak']))<1e-9
assert np.max(abs(np.diag(relative_rv(events['low']))-values['opposite']))<1e-9
assert np.max(abs(np.diag(relative_rv(events['zero']))))<1e-8
for key,ts in events.items():
    print(key,*utc(np.quantile(ts,[0,.5,1])).isot)
for key,y in values.items():print(key,*np.quantile(y,[0,.5,1]))
converted={key:utc(ts) for key,ts in events.items()}
save('extrema',[dict(series=r['series'],radius_ratio=r['radius_ratio'],
    **{key+'_UTC':stamp(ts[i]) for key,ts in converted.items()},
    **{key:round(float(y[i]),6) for key,y in values.items()}) for i,r in enumerate(ROWS)])

start=Time('2027-01-01 00:00:00',scale='utc',location=earth)
# Sample at one minute using interpolation of the smooth time correction.
fine=np.arange(15*1440)
coarse=np.arange(0,15*1440+1,30)
tb=np.interp(fine,coarse,bjd(start+coarse*u.min))
check=np.arange(13,len(fine),291)
assert np.max(abs(tb[check]-bjd(start+check*u.min)))*86400<.001
v=relative_rv(tb)
thresholds=[]
for kind,fraction in [('high',v/values['peak'][:,None]),('low',v/values['opposite'][:,None])]:
    worst=np.min(fraction,axis=0)
    print(kind,'maximin UTC', stamp(start+np.argmax(worst)*u.min), max(worst))
    for eta in [.99,.98,.95,.90]:
        ix=np.flatnonzero(worst>=eta)
        if len(ix):
            assert np.max(np.diff(ix))==1
            thresholds.append(dict(extremum=kind,min_fraction=eta,
                first_UTC=stamp(start+ix[0]*u.min),last_UTC=stamp(start+ix[-1]*u.min),
                best_minute_UTC=stamp(start+np.argmax(worst)*u.min),best_fraction=round(float(max(worst)),7)))
save('windows',thresholds)
schedule=[]
for i in range(0,len(fine),60):
    y=v[:,i]
    dt=stamp(start+i*u.min)
    row=dict(UTC=dt,btjd=round(float(tb[i]),8),
        **{key:round(float(vv),3) for key,vv in zip(('min_kms','median_kms','max_kms'),np.quantile(y,[0,.5,1]))},
        min_abs_kms=round(float(np.min(abs(y))),3),max_abs_kms=round(float(np.max(abs(y))),3))
    schedule.append(row)
    if i//1440 in [0,1,2,3,4,5,11,12,13] and i%1440 in [240,960]:
        print(dt, [round(float(k),2) for k in np.quantile(y,[0,.5,1])])
save('hourly',schedule)
