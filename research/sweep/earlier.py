"""Check peak retention on the subset through December 2023."""
import sys
import csv
from pathlib import Path
import numpy as np
from sweep import series, scan
from astropy.time import Time
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../skypatrol')
sys.path.insert(0,str(root.resolve()))
import replay
cache=Path(sys.argv[2]) if len(sys.argv)>2 else root/'cache'
all_data=replay.obtain(cache)
cut=Time('2024-01-01',scale='tdb').jd
with open('split.csv','w',newline='') as f:
    out=csv.writer(f)
    out.writerow(['kind','visits','trials','period','epoch','width','score','test_visits','test_cycles','mean_std_loss','count_below'])
    for kind in ('sub','red'):
        def subset(before):
            def use(label):
                return {i:r for i,r in all_data[label,kind].items() if (float(r['bjd'])<cut)==before}
            return series(replay.matched(use('A'),use('B'),0x617,'all'))
        t,y,_=subset(True)
        test,held,_=subset(False)
        fit=scan(t,y)
        for i in np.where(abs(fit.power-fit.power.max())<1e-8)[0]:
            P=fit.period[i]
            T=fit.transit_time[i]
            d=fit.duration[i]
            cyc=np.rint((test-T)/P)
            sel=abs(test-T-cyc*P)<d/2
            value=np.mean(held[~sel])-np.mean(held[sel]) if sel.sum()>0 else np.nan
            row=[kind,len(t),len(fit.period),P,T,d,fit.power[i],sel.sum(),len(np.unique(cyc[sel])),value,(held[sel]<0).sum()]
            print(*row,flush=True)
            out.writerow(row)
