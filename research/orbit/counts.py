"""Independent comparison to two published lists. Decimal arithmetic on catalog fields."""
from pathlib import Path
from decimal import Decimal as D
import csv,json,hashlib
root=Path('catalogs')
def table(name):
 raw=(root/name).read_text().splitlines()
 rows=[l.split('\t') for l in raw if l.strip() and not l.startswith('#')]
 assert rows[0][0]=='TIC'
 return [dict(zip(rows[0],map(str.strip,row),strict=True)) for row in rows[3:]]
g=(D('1486.45488281')-D('1483.80941343'))/D('20.15665269')
def fold(z):return abs(z-z.to_integral_value())
out={}
for short,file in [('Tang','J-AJ-170-356.tsv'),('Kostov','J-ApJS-279-50-table3.tsv')]:
 items=table(file)
 assert len(set(r['TIC'] for r in items))==len(items)
 assert not set(['232274475','232274485']).intersection(r['TIC'] for r in items)
 r=[]
 for x in items:
  if short=='Tang':f=fold(D(x['Phase1'])-D(x['Phase2']))
  else:
   if not x['T0-sec'] or not x['T0-pri']:continue
   f=fold((D(x['T0-sec'])-D(x['T0-pri']))/D(x['Per']))
  r.append((f,x['TIC']))
 z=sorted(r);small=sum(q[0]<g for q in z)
 print(short,len(items),len(z),small,z[:small+1])
 out[short]=dict(rows=len(items),pairs=len(z),shorter=small,comparison=[dict(fraction=str(q),tic=k) for q,k in z[:small+1]],sha256=hashlib.sha256((root/file).read_bytes()).hexdigest())
Path('comparison.json').write_text(json.dumps(out,indent=2))
