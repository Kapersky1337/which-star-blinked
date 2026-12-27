"""Independent linear fit on individual CCDs and geometry regressions."""
import csv
from pathlib import Path
import numpy as np
from astropy.time import Time

def read(name):
    return list(csv.DictReader(Path(name).open()))

def unpack(row, field):
    return np.fromstring(row[field].strip('()').replace('null','nan'),sep=',')

def check():
    g=read('inputs/phot.csv')
    m=np.array([float(r['g_mag']) for r in g])
    times=Time(2455197.5,np.array([float(r['g_obs_time']) for r in g]),format='jd',scale='tcb').tdb.jd-2457000
    phase=(times-1483.80941343)/20.15665269
    ix=np.where(abs(phase-np.round(phase))*20.15665269<=.08470)[0]
    ix=ix[np.argsort(times[ix])]
    # Convert relative magnitudes, independently of the flux computation.
    d=10**(.4*(m[ix]-np.median(m)))-1
    ids=[g[i]['transit_id'] for i in ix]
    spec=[r for r in read('trials.csv') if r['star']=='A' and r['model']=='main']
    assert ids==[r['transit'] for r in spec]
    assert np.allclose(d,[1/(1-float(r['loss']))-1 for r in spec],atol=3e-6,rtol=0)
    rows=[]
    for r in read('inputs/A.csv'):
        if not r['parallax_factor_al'] or not r['obs_time_bary_corr']:
            continue
        if not r['used_by_agis_al']:
            continue
        good=np.array([v.strip()=='true' for v in r['used_by_agis_al'].strip('()').split(',')])
        good[0]=False
        if good.sum()<5:
            continue
        epoch=Time(2455197.5,(unpack(r,'obs_time_tcb')[good]+float(r['obs_time_bary_corr']))/86400000000000,format='jd',scale='tcb')
        since=epoch.jyear-2017.5
        theta=np.deg2rad(unpack(r,'scan_pos_angle')[good])
        signal=unpack(r,'centroid_pos_al')[good]
        weight=1/unpack(r,'centroid_pos_error_al')[good]
        basis=np.stack([np.sin(theta),np.cos(theta),np.full(len(signal),float(r['parallax_factor_al'])),np.sin(theta)*since,np.cos(theta)*since],axis=1)
        if np.isfinite(signal).all() and np.isfinite(weight).all():
            rows.append((r['transit_id'],np.mean(epoch.tdb.jd-2457000),basis,signal,weight))
    ref=[v for v in rows if np.min(abs(v[1]-times[ix]))>.5]
    assert len(ref)==76
    X=np.vstack([v[2]*v[4][:,None] for v in ref])
    y=np.concatenate([v[3]*v[4] for v in ref])
    par=np.linalg.lstsq(X,y,rcond=None)[0]
    print('Independent CCD fit',par.round(5), 'number of detectors',len(y))
    assert abs(par[2]-.9763)<.15 and np.max(abs(par[3:]-[-2.074236,-6.395416]))<.06
    M=[]; measured=[]
    for j,name in enumerate(ids):
        _,t,basis,signal,w=next(r for r in rows if r[0]==name)
        assert abs(t-times[ix[j]])*86400<1
        r=np.average(signal-basis@par,weights=w*w)
        measured.append(float(spec[j]['shift_mas']))
        M.append(-d[j]*basis[:,:2].mean(axis=0))
        assert abs(r-measured[-1])<.10
        print(name,len(w),'weighted residual',round(r,5),'median residual',round(measured[-1],5))
    # At a fixed model separation, rotate in the sky, with angle east of north.
    points=[]
    for phi in range(360):
        vec=5*np.array([np.sin(np.deg2rad(phi)),np.cos(np.deg2rad(phi))])
        u=np.array(M)@vec
        actual=np.array(measured)
        delta=np.max(abs(u-actual))
        direct=np.array([-5*float(s['loss'])/(1-float(s['loss']))*np.cos(np.deg2rad(float(s['angle'])-phi)) for s in spec])
        assert np.max(abs(u-direct))<1.5e-5
        points.append([phi,*direct,np.max(abs(direct-actual))])
        if phi in (44,134,224,314):
            print(phi,'degrees',np.round(direct,3),'max mismatch',round(delta,4))
    with open('angles.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['position_angle_deg','prediction1_mas','prediction2_mas','prediction3_mas','max_abs_mismatch_mas'])
        w.writerows(points)
    assert max(abs(x) for x in measured)<.14
    assert points[44][-1]>.95 and points[314][-1]<.09

if __name__ == '__main__':
    check()
