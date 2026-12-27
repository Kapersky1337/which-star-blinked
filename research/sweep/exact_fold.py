"""Two off-grid boxes that select all and only the winning visits."""
import csv
from pathlib import Path
import sys
import numpy as np
from sweep import series

ROOT = Path(__file__).resolve().parent
SKY = ROOT.parent / 'skypatrol'
sys.path.insert(0, str(SKY))
import replay

JANUARY = 1486.45488281 + 145 * 20.15665269  # BJD TDB minus 2457000
HALF_WIDTH = 0.060
EXAMPLES = [(20.15650, 9), (20.15695, 60)]  # days, minutes after TESS


def distance(t, period, center):
    return abs((t - center + period / 2) % period - period / 2)


def check():
    cache = SKY / 'cache'
    if not cache.is_dir():
        raise FileNotFoundError('Run the sibling Sky Patrol replay first.')
    data = replay.obtain(cache)
    with (ROOT / 'maxima.csv').open() as f:
        winners = [r for r in csv.DictReader(f) if r['star'] == 'A']
    for kind in ('sub', 'red'):
        t, y, _ = series(replay.matched(data['A', kind], data['B', kind], 0x617, 'all'))
        rows = [r for r in winners if r['product'] == kind]
        if not rows:
            raise ValueError('No winning boxes for ' + kind)
        for period, delay in EXAMPLES:
            d = distance(t, period, JANUARY + delay / 1440)
            inside = d < HALF_WIDTH
            depth = y[~inside].mean() - y[inside].mean()
            score = 0.5 * inside.sum() * depth**2
            if inside.sum() != 13 or depth <= 0:
                raise ValueError('Unexpected visit count or depth')
            for r in rows:
                direct = distance(t, float(r['p']), float(r['epoch'])) < float(r['width']) / 2
                if not np.array_equal(inside, direct) or abs(score - float(r['power'])) > 1e-8:
                    raise ValueError('Membership or power differs from the published search')
            margin = 1440 * np.min(abs(d - HALF_WIDTH))
            print(f'{kind}  {period:.5f} d  +{delay} min  {inside.sum()} visits  '
                  f'score {score:.8f}  nearest edge {margin:.2f} min')


if __name__ == '__main__':
    check()
