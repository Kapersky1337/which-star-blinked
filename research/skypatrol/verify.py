"""Independent event-window calculation with only Python's standard library."""
import argparse
import collections
import csv
import datetime
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MED = statistics.median
P = 20.15665269
SEED = {'deep': 2458486.45488281, 'shallow': 2458483.80941343}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(line for line in f if not line.startswith('#')))


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def close(x, y):
    check(abs(x-float(y)) < 0.00000051, (x, y))


def load(cache, info):
    catalog = {}
    for row in read(cache/(info['label']+'-'+info['product']+'.csv')):
        if float(row['bjd']) > float(info['through_bjd']):
            continue
        key = row['camera'], row['image_num']
        check(key not in catalog, ('Duplicate image',key))
        catalog[key] = row
    check(len(catalog) == int(info['rows']), 'Row count mismatch')
    return catalog


def match(a, b, epoch, flags):
    groups = collections.defaultdict(list)
    for idx in a.keys() & b.keys():
        x, y = a[idx], b[idx]
        t = float(x['bjd'])
        if epoch == 'early' and t >= 2458119.5 or epoch == 'later' and t < 2458119.5:
            continue
        if any(x[k] != y[k] for k in ['field', 'band']) or abs(t-float(y['bjd'])) > 3/86400:
            continue
        if any(int(z['quality']) & flags or z.get('good_image', '1') != '1'
               or not math.isfinite(float(z['flux'])) or not 0 < float(z['flux_err']) < math.inf
               for z in (x,y)):
            continue
        groups[x['field'],x['band'],x['camera']].append((t,float(x['flux']),float(y['flux'])))
    return [t for t in groups.values() if len(t) >= 20]


def outside(t):
    return all(abs(math.remainder(t-c, P)) > .0847 for c in SEED.values())


def calculate(groups, event, baseline):
    windows = collections.defaultdict(list)
    for group in groups:
        for t,a,b in group:
            phase = math.remainder(t-SEED[event],P)
            if abs(phase) > .0847:
                continue
            number = round((t-SEED[event])/P)
            center = t-phase
            if baseline == 'local':
                ref = [q for q in group if .2 <= abs(q[0]-center) <= 7 and outside(q[0])]
                if not ref or min(ref)[0] >= center or max(ref)[0] <= center:
                    continue
            else:
                ref = group
            windows[number].append((t,MED(v[1] for v in ref)-a, MED(v[2] for v in ref)-b))
    return windows


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--cache',type=Path,default=ROOT/'cache')
    cache = arg.parse_args().cache
    source = {(v['label'],v['product']): load(cache,v) for v in read(ROOT/'inputs.csv')}
    count = 0
    for row in read(ROOT/'summary.csv'):
        groups = match(source[row['target'],row['product']], source['B',row['product']],
                       row['era'], int(row['mask'],16))
        check(sum(map(len,groups)) == int(row['pairs']), row)
        windows = calculate(groups,row['event'],row['baseline'])
        check(len(windows) == int(row['cycles']) and sum(map(len,windows.values())) == int(row['n']),row)
        if not windows:
            continue
        records = {int(d['cycle']):d for d in read(ROOT/'cycles.csv')
                   if all(row[k]==d[k] for k in ('target','product','era','mask','event','baseline'))}
        check(windows.keys() == records.keys(), row)
        for cyc,entries in windows.items():
            delta = datetime.timedelta(days=min(entries)[0]-2440587.5)
            calendar = (datetime.datetime(1970,1,1)+delta).date().isoformat()
            check(records[cyc]['first_BJD_TDB_date']==calendar and int(records[cyc]['n'])==len(entries),cyc)
            count += 1
        for column, label in [(1,'target'), (2,'B')]:
            losses = {i: MED(v[column] for v in visits) for i,visits in windows.items()}
            for index,value in losses.items():
                close(value,records[index][label+'_loss_mJy'])
            close(MED(losses.values()),row[label+'_loss_mJy'])
            check(sum(v > 0 for v in losses.values())==int(row[label+'_lower']), row)
            if column == 1 and len(losses)>1:
                leave = [MED(v for j,v in losses.items() if j!=i) for i in losses]
                close(min(leave),row['omit_min_mJy'])
                close(max(leave),row['omit_max_mJy'])
    check(count == len(read(ROOT/'cycles.csv')), 'Extra cycles')
    print(count,'cycle rows checked, including BJD dates, controls and leave-one-cycle-out ranges')


if __name__ == '__main__':
    main()
