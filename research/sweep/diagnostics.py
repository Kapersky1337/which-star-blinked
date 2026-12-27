"""Render comparable peaks and check the fast search by direct phase folding."""
import numpy as np

def check(t,y,fit,kind,name,table,peaks):
    best=fit.power.max()
    winners=np.where(abs(fit.power-best)<1.e-8)[0]
    p0=20.15665269
    tref=1486.45488281+145*p0
    for k in winners:
        p=fit.period[k]
        w=fit.duration[k]
        T=fit.transit_time[k]
        dt=(t-T)/p
        inside=abs(dt-np.rint(dt))*p < w/2
        depth=np.mean(y[~inside])-np.mean(y[inside])
        value=.5*depth**2*inside.sum()
        offset=24*(T+round((tref-T)/p)*p-tref)
        table.writerow([kind,name,p,T,w,best,offset,inside.sum(),value,depth])
    slices=np.array_split(np.arange(len(fit.period)),1200)
    for b,sel in enumerate(slices):
        idx=sel[fit.power[sel].argmax()]
        peaks.writerow([kind,name,b,fit.period[idx],fit.power[idx]])
    print('Maxima within 1e-8',len(winners),fit.period[winners[0]],fit.period[winners[-1]],flush=True)
