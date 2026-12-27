import csv,collections
from pathlib import Path
z=Path(__file__).resolve().parent.parent
def read(p):return list(csv.DictReader(open(p)))
data=read(z/'times.csv')
def phase(r,t0=1483.80941343):
 p=20.15665269
 return (float(r['bjd_minus_2457000'])-t0+p/2)%p-p/2
picks=[]
for v in data:
 if abs(phase(v))>.0847:continue
 ok=lambda a:a['band']==v['band'] and min(abs(phase(a)),abs(phase(a,1486.45488281)))>.45
 dt=lambda a:float(a['bjd_minus_2457000'])-float(v['bjd_minus_2457000'])
 vv=[v]+[a for sign in [-1,1] for a in sorted([a for a in data if ok(a) and sign*dt(a)>0],key=lambda a:abs(dt(a)))[:2]]
 for a in vv:
  picks.append(dict(event=v['expid'],expid=a['expid'],mjd=float(a['bjd_minus_2457000'])+56999.5,band=a['band'],hours=24*phase(a),mmag=a['drop_mmag']))
if __name__=='__main__':
 print(len(data))
 for r in picks:print(r['event'],r['expid'],round(r['mjd'],5),r['band'],round(r['hours'],2),r['mmag'])
