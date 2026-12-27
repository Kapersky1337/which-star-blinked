from pathlib import Path
import json,csv,math
def rows(p):
    return list(csv.DictReader(Path(p).open()))
h=Path('head.html').read_text()+Path('content.html').read_text()+Path('tail.html').read_text()
series=rows('../../research/sweep/chart.csv')
maxima=rows('../../research/sweep/maxima.csv')
text={
    'subA':'Four adjacent periods tie for first place, from 20.1566 to 20.1569 days. The search used 1,694 visits and put 13 of them in the winning box.',
    'subB':'The highest peak here is near 2 days. The strongest peak on faint A is absent at this scale. Survey cadence can produce spurious periods.',
    'redA':'Three adjacent periods tie for first place, from 20.1567 to 20.1569 days. This second measurement used 1,564 visits and put 13 of them in the winning box.',
    'redB':'The strongest match here is near 47.2 days. It uses just four visits. A peak alone is poor evidence of a physical cycle.'
}
traces={}
for key,caption in text.items():
    def take(r):
        return r['product']+r['star']==key
    scores=[round(float(r['peak_score']),4) for r in series if take(r)]
    assert len(scores)==1200
    best=[r for r in maxima if take(r)]
    traces[key]=dict(peak=float(best[0]['p']),score=float(best[0]['power']),text=caption,bins=scores)
dates={}
for kind in ['sub','red']:
    dates[kind]=[dict(label=int(r['cycle']),loss=float(r['target_loss_mJy']),images=int(r['n']),date=r['first_BJD_TDB_date']) for r in rows('../../research/skypatrol/cycles.csv') if (r['target'],r['product'],r['era'],r['mask'],r['event'],r['baseline'])==('A',kind,'all','0x617','deep','camera')]
    assert len(dates[kind])==15 and [r['label'] for r in dates[kind] if r['loss']<0]==[67]
def axis(d):
    return .8+98.4*math.log(d/2)/math.log(30)
ticks=''
for d in (2,4,8,15,30,60):
    move='-translate-x-1/2' if d not in [2,60] else '-translate-x-full' if d==60 else ''
    ticks+=f'<span class="absolute {move}" style="left:{axis(d):.4f}%">{d}</span>'
s=h.replace('__TARGET__',str(axis(20.15665269)*10)).replace('__LABELS__',ticks).replace('__DATA__',json.dumps(dict(traces=traces,dates=dates),separators=(',',':')))
from mapplot import stamps
s=s.replace('__STAMPS__',stamps('../../research/infrared/grids.json'))
assert chr(8212) not in s
Path('render.html').write_text(s)
