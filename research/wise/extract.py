"""Freeze-aware ingestion and timing of WISE profile photometry."""
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
import numpy as np
import astropy.units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download=False
iers.conf.auto_max_age=None
PERIOD=20.15665269
START=np.array([1483.80941343,1486.45488281])
HALF=.0847
BASE=.18
NAMES=['shallow','deep']
for line in Path('freeze.sha256').read_text().splitlines():
    h,name=line.split()
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h
stars={r['label']:(float(r['RA_ICRS_deg_epoch_2016']),float(r['Dec_ICRS_deg_epoch_2016']))
       for r in csv.DictReader(open('targets.csv'))}
point=SkyCoord(*stars['A'],unit='deg')
def norm(row,label):
    x,y=stars[label]
    return math.hypot((float(row['ra'])-x)*math.cos(math.radians(y)),float(row['dec'])-y)*3600
def number(value):
    return float(value) if value and value.lower() not in ('null','nan') else float('nan')
def write(name,rows):
    if not rows:
        return
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
from source import jobs,load
sources=jobs()
def data(key):
    return load(key,sources[key])
def quality(row,j):
    b='w'+str(j+1)
    mep=row['release']=='mep'
    suffix='_ep' if mep else ''
    m,err,fit=[number(row[b+k+suffix]) for k in ('mpro','sigmpro','rchi2')]
    tests={'magnitude':math.isfinite(m),'error':math.isfinite(err) and err>0,
           'fit':0<fit<=3,'SAA':number(row['saa_sep'])>5,'image':number(row['qi_fact'])>0,
           'artifact':row['cc_flags'][j:j+1]=='0','moon':row['moon_masked'][j:j+1]=='0'}
    if not mep:
        tests.update(frame=number(row['qual_frame'])>0,saturation=number(row[b+'sat'])==0,
                     photometry=row['ph_qual'][j:j+1] in ('A','B','C'))
    return m,err,fit,' '.join(k for k,v in tests.items() if not v)
def collect():
    rows=[]
    matches=[]
    for release in ['w4','w3','w2','neo','mep']:
        for star in stars:
            raw=data(release+'_'+star)
            candidates=defaultdict(list)
            for r in raw:
                sep=norm(r,star)
                frame=r['frame_id'] if release=='mep' else r['scan_id']+'_'+r['frame_num']
                if sep<=2:
                    r.update(star=star,release=release,frame=frame,dist=sep)
                    candidates[frame].append(r)
            rows.extend(min(c,key=lambda r:r['dist']) for c in candidates.values())
            matches.append(dict(release=release,star=star,rows=len(raw),within2=sum(map(len,candidates.values())),
                frames=len(candidates),ambiguous=sum(len(v)>1 for v in candidates.values()),
                other_sources=' '.join(sorted(set(r['source_id_mf'] for r in raw if norm(r,star)>2))) if release=='mep' else ''))
    write('matches',matches)
    rows.sort(key=lambda r:(r['release'],float(r['mjd']),r['star']))
    mjd=np.array([float(r['mjd']) for r in rows])
    original=np.array([r['release']!='neo' for r in rows])
    offset=np.where(original,0,np.where(mjd<57196.47882488,1.57,.57))
    t=Time(mjd,scale='utc',format='mjd',location=EarthLocation.from_geocentric(0,0,0,unit='m'))-offset*u.s
    btjd=(t.tdb+t.light_travel_time(point,kind='barycentric')).jd-2457000.
    phase=btjd[:,None]-START
    cycle=np.rint(phase/PERIOD).astype(int)
    diff=phase-cycle*PERIOD
    assert np.all(abs(np.abs(diff)-HALF)*86400>5) and np.all(abs(np.abs(diff)-BASE)*86400>5), 'Inspect a clock boundary'
    visits=0
    out=[]
    for i,r in enumerate(rows):
        if not i or r['release']!=rows[i-1]['release'] or mjd[i]-mjd[i-1]>3:
            visits+=1
        j=int(np.argmin(abs(diff[i])))
        dt=diff[i,j]
        fate=NAMES[j] if abs(dt)<=HALF else ('off' if abs(dt)>=BASE else 'guard')
        base=dict(star=r['star'],release=r['release'],frame=r['frame'],visit=visits,mjd=mjd[i],
                  utc=t[i].isot,btjd=btjd[i],nearest=NAMES[j],cycle=cycle[i,j],hours=24*dt,window=fate,
                  sep_arcsec=round(r['dist'],4),nb=r['nb'],moon=r['moon_masked'],cc=r['cc_flags'])
        for b in range(2):
            m,err,fit,why=quality(r,b)
            out.append(dict(**base,band='W'+str(b+1),mag=m,err=err,rchi2=fit,passed=int(not why),rejected=why))
    # The full source-level table is used in memory only.
    print('Minimum edge distance in seconds',np.min(abs(np.abs(diff)-HALF))*86400,np.min(abs(np.abs(diff)-BASE))*86400)
    return out
if __name__=='__main__':
    print('individual measurements',len(collect()))
