"""Recreate the ASAS-SN public tables without distributing survey measurements."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import statistics
import time
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
PERIOD = 20.15665269
CENTERS = np.array([1486.45488281, 1483.80941343])
HALF = .08470
COLUMNS = 'bjd,camera,field,band,image_num,aperture,flux,flux_err,quality,detected,good_image'.split(',')
NAMES = ['deep', 'shallow']


def require(ok, why):
    if not ok:
        raise ValueError(why)


def validated(series, payload):
    lines = payload.decode('utf-8-sig').splitlines()
    headers = {k: v.strip() for k, v in
               (line[2:].split(':', 1) for line in lines if line.startswith('# ') and ':' in line)}
    require(headers['time'] == 'bjd TDB, jd UTC', 'Unexpected time convention')
    require(json.loads(headers['units'])['flux'] == 'mJy', 'Unexpected flux unit')
    require(headers['quality_version'].startswith('Q5'), 'Unexpected quality mask version')
    require(str(json.loads(headers['object'])['star_id']) == series['star_id'], 'Wrong target')
    require(headers['release_id'] == series['release'] and headers['serve_id'] == series['serve'],
            'Survey release changed. Supply a local copy of the listed release.')
    rows = [r for r in csv.DictReader(l for l in lines if not l.startswith('#'))
            if float(r['bjd']) <= float(series['through_bjd'])]
    canonical = '\n'.join(sorted(','.join(r.get(k, '') for k in COLUMNS) for r in rows))
    fingerprint = hashlib.sha256(canonical.encode()).hexdigest()
    require(len(rows) == int(series['rows']) and fingerprint == series['science_sha256'],
            'Earlier observations or formats changed. Do not mix new data into this check.')
    images = set()
    data = {}
    for r in rows:
        frame = (r['camera'], r['image_num'])
        require(frame not in images, 'Duplicate camera and exposure number')
        images.add(frame)
        if r.get('good_image', '1') != '1':
            continue
        idx = (r['camera'], r['field'], r['band'], r['image_num'])
        data[idx] = r
    return data


def obtain(cache):
    cache.mkdir(parents=True, exist_ok=True)
    sources = {}
    with (ROOT / 'inputs.csv').open() as f:
        records = list(csv.DictReader(f))
    for info in records:
        key = (info['label'], info['product'])
        name = '-'.join(key) + '.csv'
        path = cache / name
        if path.exists():
            sources[key] = validated(info, path.read_bytes())
        else:
            with urlopen(info['url'], timeout=90) as response:
                raw = response.read(4_000_001)
            require(len(raw) <= 4_000_000, 'Unexpectedly large response')
            sources[key] = validated(info, raw)
            path.write_bytes(raw)
            time.sleep(.7)
        print(name, 'verified', info['rows'], flush=True)
    return sources


def matched(first, second, mask, era):
    grouped = {}
    for key in sorted(first.keys() & second.keys()):
        a, b = first[key], second[key]
        t = float(a['bjd']) - 2457000
        if era != 'all' and (t < 1119.5) != (era == 'early'):
            continue
        if (int(a['quality']) | int(b['quality'])) & mask:
            continue
        if abs(float(a['bjd']) - float(b['bjd'])) * 86400 > 3:
            continue
        if not all(math.isfinite(float(q['flux'])) and 0 < float(q['flux_err']) < math.inf
                   for q in (a, b)):
            continue
        grouped.setdefault(key[:3], []).append((t, float(a['flux']), float(b['flux']), int(a['detected'])))
    result = []
    for key, values in grouped.items():
        if len(values) < 20:
            continue
        t, a, b, detected = np.array(sorted(values)).T
        a0, b0 = np.median(a), np.median(b)
        a, b = a-a0, b-b0
        # Secondary diagnostic. A signed difference flux may have a near-zero median.
        # Standardizing B here sets the regression scale, not a physical brightness.
        u = b / (b0 if b0 else 1)
        bins = [(np.median(u[z]), np.median(a[z])) for z in np.array_split(np.argsort(u), 8)]
        slope = statistics.median((v-y)/(w-x) for (x,y),(w,v) in itertools.combinations(bins, 2) if x != w)
        result.append((key, t, np.column_stack((a, b, a-slope*u)), detected))
    return result


def windows(groups, shift):
    epochs = CENTERS + shift
    collected = {}
    for _, t, f, detected in groups:
        cycles = np.rint((t[:, None]-epochs)/PERIOD).astype(int)
        delta = t[:, None]-epochs-cycles*PERIOD
        inside = np.abs(delta) <= HALF
        outside = ~inside.any(axis=1)
        for j, name in enumerate(NAMES):
            for i in np.flatnonzero(inside[:, j]):
                cycle = int(cycles[i, j])
                center = epochs[j] + cycle*PERIOD
                prior = (t[i], -f[i], detected[i])
                collected.setdefault((name, 'camera', cycle), []).append(prior)
                section = slice(np.searchsorted(t, center-7), np.searchsorted(t, center+7, side='right'))
                dt = t[section]-center
                ok = outside[section] & (abs(dt) >= .2)
                if np.any(ok & (dt < 0)) and np.any(ok & (dt > 0)):
                    loss = np.median(f[section][ok], axis=0)-f[i]
                    collected.setdefault((name, 'local', cycle), []).append((t[i], loss, detected[i]))
    result = {}
    for (event, baseline, cycle), visits in sorted(collected.items()):
        date = min(r[0] for r in visits)
        residual = np.median([r[1] for r in visits], axis=0)
        det = sum(r[2] for r in visits)
        result.setdefault((event, baseline), []).append((cycle,date,len(visits),det,residual))
    return result


def aggregate(events):
    if not events:
        return np.array([0, 0, np.nan, np.nan, np.nan])
    return np.r_[len(events), sum(r[2] for r in events), np.median([r[4] for r in events], axis=0)]


def analyze(sources, label, product, era, mask, cycles, overview):
    data = matched(sources[label, product], sources['B', product], mask, era)
    actual = windows(data, 0.)
    total = sum(len(q[1]) for q in data)
    case = [label, product, era, hex(mask)]
    # A phase shift always moves both event windows and their exclusion regions.
    compare = label == 'A' and (product == 'red' or era == 'all')
    shifted = {k: [] for k in actual}
    if compare:
        for i in range(1, 1000):
            blocks = windows(data, i*PERIOD/1000)
            for k in actual:
                shifted[k].append(aggregate(blocks.get(k, [])))
    for key in itertools.product(NAMES, ('camera', 'local')):
        events = actual.get(key, [])
        base = case + list(key)
        if not events:
            overview.append(base+[total,0,0]+['']*12)
            continue
        for cycle, date, count, detections, loss in events:
            day = Time(2457000, date, format='jd', scale='tdb').isot[:10]
            cycles.append(base+[cycle,day,count,*loss])
        values = aggregate(events)
        losses = np.array([event[4] for event in events])
        positives = (losses > 0).sum(axis=0)
        fraction = sum(r[3] for r in events)/values[1] if product == 'red' else ''
        omit = [np.median(np.delete(losses[:,0], i)) for i in range(len(events))] if len(events)>1 else []
        test = ['']*4
        if compare:
            ref = np.array(shifted[key])
            eligible = ref[:,0] >= len(events)
            test = [int(eligible.sum()), *(ref[eligible,2:] >= values[2:]).sum(axis=0)]
            if mask == 0x617 and era == 'all' and key[0] == 'deep':
                hits = np.flatnonzero(eligible & (ref[:,2] >= values[2]))
                offsets = [(int(i+1) if i<500 else int(i-999), round(float(ref[i,2]),8)) for i in hits]
                print(product, key[1], 'matching grid offsets and losses', offsets)
        overview.append(base+[total,len(events),int(values[1]),*positives[:2],*values[2:],fraction,
                              min(omit,default=''),max(omit,default=''),*test])
    print(*case, total, 'usable pairs', flush=True)


def save(path, columns, records):
    keys = columns.split(',')
    with path.open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(keys)
        for row in records:
            require(len(row)==len(keys), 'Unexpected table width')
            w.writerow([f'{v:.6f}' if isinstance(v,(float,np.floating)) else v for v in row])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,default=ROOT/'cache')
    args = parser.parse_args()
    sources = obtain(args.cache)
    cycles, overview = [], []
    for label, product in itertools.product(('A','C'),('red','sub')):
        for era in ('all','early','later') if label=='A' else ('all',):
            analyze(sources,label,product,era,0x617,cycles,overview)
    analyze(sources,'A','red','all',0xffff,cycles,overview)
    fields = 'target,product,era,mask,event,baseline,'
    save(args.cache/'cycles.csv', fields+'cycle,first_BJD_TDB_date,n,target_loss_mJy,B_loss_mJy,adjusted_target_loss_mJy', cycles)
    save(args.cache/'summary.csv', fields+'pairs,cycles,n,target_lower,B_lower,target_loss_mJy,B_loss_mJy,adjusted_target_loss_mJy,detection_fraction,omit_min_mJy,omit_max_mJy,eligible_shifts,target_ge,B_ge,adjusted_ge', overview)
    for name in ('summary.csv','cycles.csv'):
        if (ROOT/name).exists():
            require((ROOT/name).read_text()==(args.cache/name).read_text(), name+' differs from the reference table.')
            print(name, 'matched')


if __name__=='__main__':
    main()
