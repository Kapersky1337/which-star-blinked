"""Gaia visit-level along-scan position test for TIC 232274475."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

def read(p):
    with open(p, newline='') as f:
        return list(csv.DictReader(f))

def write(p, records):
    with open(p,'w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)

def array(x):
    if not x:
        return np.full(10,np.nan)
    return np.array([float(v.strip() or 'nan') for v in x.strip('()').split(',')])

def inputs():
    inputs = Path('inputs')
    t = read(inputs/'phot.csv')
    g = np.array([float(v['g_flux'] or 'nan') for v in t])
    b = np.array([float(v['g_obs_time'] or 'nan') for v in t])
    btjd=b-1802.5-1.550519768e-8*(b+2455197.5-2443144.5003725)-.0000655/86400
    P=20.15665269
    dt = (btjd-1483.80941343+P/2)%P-P/2
    ix = np.where((np.abs(dt)<=.1694/2)&np.isfinite(g))[0]
    ix=ix[np.argsort(btjd[ix])]
    assert len(ix)==3
    assert {t[i]['transit_id'] for i in ix}==set(['37602977353233257','91104105295790861','91108197548619110'])
    center = np.nanmedian(g)
    # J2010.0 TCB and the photometric time zero are both JD 2455197.5.
    return (b[ix],center/g[ix]-1,[t[i]['transit_id'] for i in ix])

def load(star,method):
    records=[]
    for r in read(Path('inputs')/(star+'.csv')):
        t=(array(r['obs_time_tcb'])+float(r['obs_time_bary_corr'] or 'nan'))/8.64e13
        angle=array(r['scan_pos_angle'])
        w=array(r['centroid_pos_al'])
        used=np.array([x.strip()=='true' for x in r['used_by_agis_al'].strip('()').split(',')])
        m=np.isfinite(w)&np.isfinite(angle)&np.isfinite(t)
        m[0]=False
        if method!='all':
            m &= used
        if np.sum(m)<5 or not r['parallax_factor_al']:
            continue
        q=np.deg2rad(angle[m])
        u,v=np.sin(q),np.cos(q)
        tau=t[m]/365.25-7.5
        col=array(r['colour_factor_al'])[m]
        X=[np.mean(u),np.mean(v),float(r['parallax_factor_al']),np.mean(u*tau),np.mean(v*tau)]
        if not np.isfinite(X).all():
            continue
        y= (np.mean if method=='mean' else np.median)(w[m])
        if method.startswith('color'):
            y+=float(method[5:])*np.median(col) if (abs(t[m].mean()-visits)<.001).any() else 0.
        records.append((np.mean(t[m]),X,y,r['transit_id'],int(m.sum()),np.median(col),r['blended'],r['multipeak']))
    return sorted(records)

def solve(X,y):
    start=np.linalg.lstsq(X,y,rcond=None)[0]
    o=least_squares(lambda z:X@z-y,start,loss='soft_l1',f_scale=.15)
    assert o.success
    return o.x

def analyze(name,mode):
    rows=load(name,mode)
    t,X,y,tid,n,col,blend,multi=map(np.array,zip(*rows))
    i=np.argmin(abs(t[:,None]-visits),axis=0)
    seen=abs(t[i]-visits)*86400<10
    i=i[seen]
    if name=='A':
        assert (tid[i]==ids).all()
    good=np.min(abs(t[:,None]-visits),axis=1)>.5
    beta=solve(X[good],y[good])
    diff=y-X@beta
    control=np.full(len(y),np.nan)
    for j in np.where(good)[0]:
        keep=good&(abs(t-t[j])>.5)
        control[j]=y[j]-X[j]@solve(X[keep],y[keep])
    sigma=1.4826*np.median(abs(control[good]-np.median(control[good])))
    q95=np.quantile(abs(control[good]),.95)
    out=[]
    if mode=='main':
        print(name,len(rows), 'fit',beta.round(4),'sigma',round(sigma,4), 'p95 abs',round(q95,4))
        write(name+'-visits.csv',[dict(id=tid[j],tcb_2010=t[j],n=n[j],angle_deg=np.rad2deg(np.arctan2(*X[j,:2])),color_factor=col[j],blended=blend[j],multipeak=multi[j],used_for_model=int(good[j]),test=int(j in i),residual_mas=control[j] if good[j] else diff[j]) for j in range(len(rows))])
    for k,j in enumerate(i):
        z=dict(star=name,model=mode,transit=tid[j],dt_sec=(t[j]-visits[seen][k])*86400,n=n[j],angle=np.rad2deg(np.arctan2(*X[j,:2])),col=col[j],shift_mas=diff[j],sigma=sigma,p95_abs=q95,controls_ge=np.sum(abs(control[good])>=abs(diff[j])),controls=int(good.sum()),loss=1-1/(1+scale[k]) if name=='A' else '',offset_mas=-diff[j]/scale[k] if name=='A' else '',noise_scale_mas=q95/scale[k] if name=='A' else '')
        out.append(z)
        if mode=='main':
            print(tid[j],n[j],np.round([z['dt_sec'],z['angle'],diff[j],col[j]],4),z['controls_ge'])
    if name=='A':
        H=-scale[:,None]*X[i,:2]
        u,s,vt=np.linalg.svd(H,full_matrices=False)
        sky=np.linalg.lstsq(H,diff[i],rcond=None)[0]
        if mode=='main':
            print('condition',s[0]/s[1], 'angle',np.rad2deg(np.arctan2(*vt[0]))%180, 'nominal scales',sigma/s, 'sky',sky)
    return out

if __name__=='__main__':
    visits,scale,ids=inputs()
    out=[]
    for star in 'ABC':
        for method in ['main','all','mean']+(['color0.02','color-0.02'] if star=='A' else []):
            out.extend(analyze(star,method))
    write('trials.csv',out)
