"""Check TESS camera geometry for TIC 232274475, using MIT sector attitudes."""
import csv,io
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from tess_stars2px import tess_stars2px_function_entry as project, tess_stars2px_reverse_function_entry as reverse
TIC,RA,DEC=232274475,92.0301168,0.703441
sky=SkyCoord(RA,DEC,unit='deg')
boresights=list(csv.DictReader(open('boresights.csv')))
explicit=''.join(' '.join(a[q] for q in ['sector','ra','dec','roll'])+'\n' for a in boresights)
result=project(TIC,RA,DEC,sectorOverrideFile=io.StringIO(explicit))
sc=result[-1]
assert list(result[3])==[111]
on={int(n):tuple(v) for n,*v in zip(*result[3:8])}
def geometry():
 for j,b in enumerate(boresights):
  s=int(b['sector'])
  bore=SkyCoord([float(b[f'c{i}ra']) for i in range(1,5)],[float(b[f'c{i}dec']) for i in range(1,5)],unit='deg')
  sep=sky.separation(bore).deg
  col=on.get(s,('','','',''))
  # Sample all detector perimeters from illuminated-edge to illuminated-edge.
  pts=[]
  for c in range(1,5):
   for detector in range(1,5):
    for q in np.linspace(0,2047,17):
     for x,y in [(45+q,1),(45+q,2048),(45,1+q),(2092,1+q)]:
      ra,dec,_=reverse(s,c,detector,x,y,scInfo=sc)
      pts.append([ra,dec])
  off=sky.separation(SkyCoord(np.array(pts),unit='deg')).deg
  yield dict(sector=s,from_date=b['start'],until=b['end'],nearest_camera=np.argmin(sep)+1,nearest_axis_deg=round(min(sep),5),nearest_sampled_perimeter_deg=round(min(off),5),camera=col[0],ccd=col[1],column=col[2],row=col[3])
rows=list(geometry())
with open('coverage.csv','w') as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
default=project(TIC,RA,DEC)
print('Default sectors',default[3].tolist())
assert list(default[3])==[6,33,87,111]
print(Path('coverage.csv').read_text())
