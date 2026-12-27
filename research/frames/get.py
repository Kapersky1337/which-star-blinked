from pathlib import Path
import csv,collections,requests,hashlib
from concurrent.futures import ThreadPoolExecutor
def read(p):return list(csv.DictReader(open(p)))
raw={r['expid']:r for r in read('../metadata.csv')}
times=read('../times.csv')
def url(r):
 n=r['filefracday']; f=r['filtercode']; assert r['field']=='409' and r['ccdid']=='0xf' and r['qid']=='0x2'
 return f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{n[:4]}/{n[4:8]}/{n[8:]}/ztf_{n}_000409_{f}_c15_o_q2_sciimg.fits?center=92.035717,0.710427&size=240arcsec&gzip=false"
def selected():
 for v in times:
  if v['inside']!='1':continue
  OK=lambda a:a['band']==v['band'] and abs(float(a['delta']))>.45 and abs(float(a['delta'])+2.645)>.45
  d=lambda a:float(a['bjd_minus_2457000'])-float(v['bjd_minus_2457000'])
  for a in [v]+[a for sign in [-1,1] for a in sorted([a for a in times if OK(a) and sign*d(a)>0],key=lambda a:abs(d(a)))[:2]]:
   yield v['expid'],a['expid'],url(raw[a['expid']])
