"""Compare the grid, chart samples, calendar offsets and direct folds."""
import csv
import numpy as np
from pathlib import Path
def rows(name):
    with Path(name+'.csv').open() as f:
        return list(csv.DictReader(f))
chart=rows('chart')
top=rows('maxima')
for product in ('sub','red'):
    for name in 'AB':
        def select(x):
            return x['star']==name and x['product']==product
        c=list(filter(select,chart))
        m=list(filter(select,top))
        assert len(c)==1200 and len(m)>0
        assert set(int(v['bin']) for v in c)==set(range(1200))
        assert all(float(v['peak_period'])<float(w['peak_period']) for v,w in zip(c,c[1:]))
        assert abs(max(float(v['peak_score']) for v in c)-float(m[0]['power']))<1e-8
        assert all(abs(float(v['power'])-float(v['check_power']))<1e-6 for v in m)
        if name=='A':
            assert all(abs(float(v['p'])-20.15665269)<.001 for v in m)
            assert all(int(v['n_used'])==13 for v in m)
            assert all(abs(float(v['jan_offset_h']))<2 for v in m)
        print(product,name,'maxima',len(m))
assert len(rows('split'))==6
assert all(abs(float(v['period'])-20.15665269)<.001 for v in rows('split'))
