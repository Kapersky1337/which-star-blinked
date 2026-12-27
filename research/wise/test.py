"""Replay prespecified visit-level, control and phase-shift tests."""
from extract import *
from statistics import median
from itertools import groupby

def groups(rows,star,band,overlap=False,single=False):
    keep=[r for r in rows if r['star']==star and r['band']==band and (r['release']=='mep')==overlap
        and r['passed'] and (not single or int(r['nb'])<=1)]
    return [list(g) for _,g in groupby(keep,key=lambda r:r['visit'])]
def score(visits,stream,half=HALF,shift=0.,details=False):
    x=[]
    for group in visits:
        ins=[]
        out=[]
        for r in group:
            t=r['btjd']-shift
            dd=[abs((t-s+PERIOD/2)%PERIOD-PERIOD/2) for s in START]
            if dd[stream]<=half:
                ins.append(r)
            if min(dd)>=BASE:
                out.append(r)
        if not ins or len(out)<4: continue
        base=median(r['mag'] for r in out)
        delta=median(r['mag']-base for r in ins)
        x.append((ins,out,base,delta))
    if details:return x
    return len(x),sum(len(q[0]) for q in x),median(q[3] for q in x) if x else None

def randomization(events):
    if not events: return
    rng=np.random.default_rng(232274475)
    null=[]
    for ins,out,_,_ in events:
        a=np.array([r['mag'] for r in (ins+out)])
        m=rng.random((10000,len(a))).argsort(axis=1)
        null.append(np.median(a[m[:,:len(ins)]],axis=1)-np.median(a[m[:,len(ins):]],axis=1))
    z=np.median(np.array(null),axis=0)
    observed=median(event[3] for event in events)
    # Keep numerical equality under binary floating point.
    count=np.count_nonzero(z>=observed-1.e-12)
    threshold=np.quantile(z,.95)
    return dict(observed=observed,n=10000,ge=int(count),tail=(count+1)/10001,
        null95=threshold,injection_030=float(np.mean(z+.30>threshold+1e-12)))

def shifted_clock(visits,real):
    if not real:return
    m=len(real)
    n=sum(len(e[0]) for e in real)
    s=median(e[3] for e in real)
    items=[]
    for j in range(1,2001):
        v,i,d=score(visits,1,shift=j*PERIOD/2001)
        if v>=m and i>=n:
            items.append(dict(index=j,visit_count=v,n_points=i,score=d))
    # Report which shifts tie the original observation, without duplicating the raw frames.
    return dict(eligible=len(items),ge_indices=[it['index'] for it in items if it['score']>=s-1e-12])

def list_events(rows):
    result=[]
    for star in stars:
        for band in ('W1','W2'):
            for overlap in (False,True):
                for j,name in enumerate(NAMES):
                    v=groups(rows,star,band,overlap)
                    inside=[r for r in rows if r['star']==star and r['band']==band and r['window']==name
                            and (r['release']=='mep')==overlap]
                    n,w,s=score(v,j)
                    result.append(dict(star=star,band=band,release_set='AllWISE' if overlap else 'original+NEO',
                        window=name,raw=len(inside),accepted=sum(r['passed'] for r in inside),
                        usable_visits=n,usable_points=w,delta_mag=s))
    write('summary',result)
    event_rows=[]
    for r in rows:
        if r['window']=='off':continue
        other=[a['mag'] for a in rows if a['star']==r['star'] and a['visit']==r['visit'] and a['band']==r['band'] and a['window']=='off' and a['passed']]
        b=median(other) if len(other)>=4 else None
        event_rows.append(dict(**r,n_base=len(other),base=b,residual=r['mag']-b if b is not None and r['passed'] else None))
    return event_rows

def recovery(rows):
    entries=[]
    for band in ('W1','W2'):
        frame={};source={}
        for r in rows:
            if r['band']!=band or r['release']=='mep':continue
            key=(r['release'],r['frame'])
            if key in frame:assert r['window']==frame[key]
            frame[key]=r['window']
            source[(key,r['star'])]=r
        for s in stars:
            for w in ('shallow','deep','guard','off'):
                all_ids=[f for f in frame if frame[f]==w]
                found=[source[(f,s)] for f in all_ids if (f,s) in source]
                entries.append(dict(star=s,band=band,window=w,union=len(all_ids),found=len(found),accepted=sum(r['passed'] for r in found)))
    write('recovery',entries)

def run():
    rows=collect()
    events=list_events(rows)
    recovery(rows)
    v=groups(rows,'A','W1')
    real=score(v,1,details=True)
    results=dict(primary=randomization(real),clock=shifted_clock(v,real),
                 unblended=score(groups(rows,'A','W1',single=True),1),
                 extended=score(v,1,half=.125))
    Path('tests.json').write_text(json.dumps(results,indent=2)+'\n')
    print(results)
    return rows,events
if __name__=='__main__':
    run()
