"""Run from this directory with Python 3.10 or newer. No packages required."""
import csv
from hashlib import sha256
import json
from math import cos, hypot, radians
from pathlib import Path
from statistics import median, mean, quantiles
from itertools import combinations

def rows(key):
    path = Path('archive', key+'.csv')
    assert sha256(path.read_bytes()).hexdigest() == json.loads(path.with_suffix('.json').read_text())['sha256']
    return list(csv.DictReader(path.open()))
def write(path, data):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=data[0].keys())
        w.writeheader()
        w.writerows(data)
def dist(r, s, x='ra', y='dec'):
    return 3600*hypot((float(r[x])-float(s['ra']))*cos(radians(float(s['dec']))),float(r[y])-float(s['dec']))
def mad(x):
    m = median(x)
    return 1.4826 * median(abs(y-m) for y in x)
def stats(x):
    m = median(x)
    a = [abs(y-m) for y in x]
    return dict(n=len(x),median=round(m,5),robust_sigma=round(mad(x),5),
                p95_abs=round(quantiles(a,n=100,method='inclusive')[94],5),
                max_abs=round(max(a),5),over_005=sum(y>.05 for y in a))
def mag(r):
    return float(r['mag'])
def magsum(table, labels, e):
    return mean(mag(table[k][e]) for k in labels)
def match(d,labels):
    ids = sorted(set.intersection(*(set(d[k]) for k in labels)),key=int)
    for e in ids:
        group = [d[k][e] for k in labels]
        assert len({r['field'] for r in group})==1
        assert len({r['mjd'] for r in group})==1
    return ids

stars={r['label']:r for r in csv.DictReader(open('field.csv'))}
ztf={k:rows(k) for k in stars}
for t in csv.DictReader(open('targets.csv')):
    if t['label'] in stars:
        s=stars[t['label']]
        assert (s['source_id'],s['ra'],s['dec'])==(t['Gaia_DR3_id'],t['RA_ICRS_deg_epoch_2016'],t['Dec_ICRS_deg_epoch_2016'])
ps,gaia=rows('PS1'),rows('IRGAIA')
neighbors=[]
for k,s in stars.items():
    g=sorted(gaia,key=lambda r: dist(r,s))
    q=sorted([r for r in ps if float(r['rMeanPSFMag'])>0],key=lambda r:dist(r,s,'raMean','decMean'))
    assert g[0]['source_id']==s['source_id'] and dist(q[0],s,'raMean','decMean')<.35
    p=q[0]
    nearest=next(r for r in q[1:] if int(r['nDetections'])>=3)
    if k in 'CDE':
        stack=[r for r in rows(k+'stack') if r['primaryDetection']=='1' and r['bestDetection']=='1']
        assert any(dist(r,s,'raStack','decStack')<.5 for r in stack)
        assert not any(.5<dist(r,s,'raStack','decStack')<8 for r in stack)
    neighbors.append(dict(star=k,gaia_next=g[1]['source_id'],gaia_sep_arcsec=round(dist(g[1],s),3),
        gaia_next_G=g[1]['phot_g_mean_mag'],ps_id=p['objID'],ps_r=round(float(p['rMeanPSFMag']),4),
        ps_g_r=round(float(p['gMeanPSFMag'])-float(p['rMeanPSFMag']),4),ps_next=nearest['objID'],
        ps_sep_arcsec=round(dist(nearest,s,'raMean','decMean'),3),ps_next_r=round(float(nearest['rMeanPSFMag']),4)))
write('neighbors.csv',neighbors)

measurements,pairs,matched,comparisons,events,checks=[],[],[],[],[],[]
drifts=[]
for band in ('zr','zg'):
    d={}
    for k,s in stars.items():
        allrows=[r for r in ztf[k] if r['filtercode']==band]
        good=[r for r in allrows if int(r['catflags'])==0]
        d[k]={r['expid']:r for r in good}
        assert len(d[k])==len(good)
        offsets=[dist(r,s) for r in good]
        assert max(offsets)<1
        measurements.append(dict(star=k,band=band,raw=len(allrows),objects=' '.join(sorted(set(r['oid'] for r in allrows))),
             offset_med=round(median(offsets),3),offset_max=round(max(offsets),3),
             median_magerr=round(median(float(r['magerr']) for r in good),5),**stats([mag(r) for r in good])))
    for a,b in combinations('CDEFH',2):
        ids=match(d,a+b)
        y=[mag(d[a][e])-mag(d[b][e]) for e in ids]
        pairs.append(dict(stars=a+b,band=band,**stats(y)))
        if a+b!='CD':
            continue
        med=median(y)
        for e,v in zip(ids,y):
            r=d[a][e]
            matched.append(dict(band=band,expid=e,field=r['field'],mjd=r['mjd'],date=r['filefracday'][:8],
                C_minus_D=round(v,6),residual=round(v-med,6),error=hypot(float(r['magerr']),float(d[b][e]['magerr'])),
                **{k:d[k][e]['mag'] if e in d[k] else '' for k in stars}))
        for field in ('409','1454'):
            for year in ['all']+[str(n) for n in range(2018,2026)]:
                selected=[v for e,v in zip(ids,y) if d[a][e]['field']==field and (year=='all' or d[a][e]['filefracday'].startswith(year))]
                if len(selected)>1:
                    checks.append(dict(band=band,field=field,year=year,**stats(selected)))
    common=[i for i in match(d,'CDE') if d['C'][i]['field']=='409']
    for a,b in combinations('CDE',2):
        times=[float(d[a][e]['mjd']) for e in common]
        mags=[mag(d[a][e])-mag(d[b][e]) for e in common]
        points=sorted(zip(times,mags))
        slopes=[(v-u)*365.25/(t-s) for (s,u),(t,v) in combinations(points,2) if t>s]
        shifts=[abs(v-u) for (s,u),(t,v) in combinations(points,2) if 1<(t-s)*24<6]
        drifts.append(dict(band=band,stars=a+b,n=len(points),years=round((max(times)-min(times))/365.25,2),
            annual_mag_slope=round(median(slopes),6),pairs_1_to_6_hours=len(shifts),
            max_abs_change=round(max(shifts),6) if shifts else ''))
    for group in ('C','D','E','F','H','CD','CE','DE','CDE','CDF','CDEH','CDEFH'):
        ids=match(d,'ACDEFH')
        x=[mag(d['A'][e])-magsum(d,group,e) for e in ids]
        comparisons.append(dict(band=band,ref=group,**stats(x)))
    if band=='zr':
        ids=match(d,'ACDE')
        bases={k:median(mag(d[k][i]) for i in ids) for k in 'ACDE'}
        for i in ids:
            rem={k:mag(d[k][i])-bases[k] for k in 'ACDE'}
            if rem['A']>.25:
                events.append(dict(expid=i,date=d['A'][i]['filefracday'][:8],n=len(ids),
                    **{k:round(v,5) for k,v in rem.items()},
                    **{'A_minus_'+k:round(rem['A']-mean(rem[j] for j in k),5) for k in ['C','D','E','CD','CDE']}))
for filename,data in zip(['stars','pairs','matched','performance','dips','annual','drift'],[measurements,pairs,matched,comparisons,events,checks,drifts]):
    write(filename+'.csv',data)
