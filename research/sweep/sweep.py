"""Search all phases of ground data on a fixed grid, compare with TESS only afterward."""
import sys
from pathlib import Path
import csv
import numpy as np
from astropy.timeseries import BoxLeastSquares

def series(groups):
    rows=[]
    for key,t,pair,_ in groups:
        blocks=np.split(np.arange(len(t)),1+np.where(np.diff(t)>20/1440)[0])
        if len(blocks)<20:
            continue
        centers=np.array([np.median(t[ix]) for ix in blocks])
        v=np.array([np.median(pair[ix,:2],axis=0) for ix in blocks])
        v-=np.median(v,axis=0)
        scale=1.4826*np.median(abs(v),axis=0)
        v=np.clip(v/scale,-5,5)
        assert np.all(np.isfinite(v))
        rows.extend(zip(centers,*v.T))
    return np.array(sorted(rows)).T

def scan(t,y):
    periods=2*np.exp(np.arange(0,np.log(60/2),.025/np.ptp(t)))
    grid=BoxLeastSquares(t,y)
    return grid.power(periods,[.12,.17,.24],objective='likelihood',method='fast',oversample=10)

def report(product,label,t,y,fit):
    p_tess=20.15665269
    span=np.ptp(t)
    mask=np.abs(fit.period/p_tess-1)*span<=.125
    j=np.where(mask)[0][np.argmax(fit.power[mask])]
    best=[]
    rows=[]
    for i in np.argsort(-fit.power):
        if not best or min(abs(1/fit.period[k]-1/fit.period[i]) for k in best)>1/span:
            best.append(i)
            if len(best)==10:
                break
    print(product,label,len(fit.period),'periods',len(t),'visits',float(t.min()),float(t.max()),flush=True)
    for rank,i in enumerate([j]+best):
        p=fit.period[i]
        T=fit.transit_time[i]
        w=fit.duration[i]
        cycle=np.round((t-T)/p)
        inside=np.abs(t-T-p*cycle)<w/2
        def offset(epoch):
            return 24*(T-epoch-p*np.round((T-epoch)/p))
        rec=[product,label,rank or 'comparison',len(t),len(fit.period),np.sum(fit.power>fit.power[i]),p,fit.power[i],T,w,int(inside.sum()),len(set(cycle[inside])),offset(1486.45488281),offset(1483.80941343),offset(1486.45488281+145*p_tess)]
        rows.append(rec)
        if rank<=4:
            print(*[round(x,5) if isinstance(x,float) else x for x in rec],flush=True)
    return rows

if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../skypatrol')
    sys.path.insert(0,str(root.resolve()))
    import replay
    base=Path(sys.argv[2]) if len(sys.argv)>2 else root/'cache'
    inputs=replay.obtain(base)
    from diagnostics import check
    with open('maxima.csv','w',newline='') as table, open('chart.csv','w',newline='') as peaks, open('peaks.csv','w',newline='') as f:
        table_writer=csv.writer(table)
        chart_writer=csv.writer(peaks)
        table_writer.writerow('product,star,p,epoch,width,power,jan_offset_h,n_used,check_power,depth'.split(','))
        chart_writer.writerow('product,star,bin,peak_period,peak_score'.split(','))
        writer=csv.writer(f)
        writer.writerow('product,star,position,visits,trials,n_stronger,period,power,epoch,duration,n_used,n_cycles,dt_deep_h,dt_shallow_h,dt_jan_h'.split(','))
        for product in ('sub','red'):
            t,a,b=series(replay.matched(inputs['A',product],inputs['B',product],0x617,'all'))
            for label,y in (('A',a),('B',b)):
                fit=scan(t,y)
                writer.writerows(report(product,label,t,y,fit))
                check(t,y,fit,product,label,table_writer,chart_writer)
                f.flush()
                table.flush()
                peaks.flush()
