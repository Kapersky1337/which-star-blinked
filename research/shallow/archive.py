from pick import *
from concurrent.futures import ThreadPoolExecutor
import requests,time,hashlib
from astropy.io import fits
ref={r['expid']:r for r in read(z/'comparisons/archive/A.csv') if r['field']=='409'}
def fetch(o):
 r=ref[o['expid']]
 assert r['ccdid']=='0xf' and r['qid']=='0x2' and abs(float(r['mjd'])-o['mjd'])<.008
 n=r['filefracday'];f=r['filtercode'];p=Path('frames')/(o['expid']+'.fits')
 link=f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{n[:4]}/{n[4:8]}/{n[8:]}/ztf_{n}_000409_{f}_c15_o_q2_sciimg.fits?center=92.035717,0.710427&size=240arcsec&gzip=false"
 if not p.exists():
  for j in range(3):
   try:
    a=requests.get(link,timeout=35)
    if a.status_code==200 and a.content.startswith(b'SIMPLE'):
     p.write_bytes(a.content);break
    print('retry',o['expid'],a.status_code,flush=True)
    if a.status_code in (404,401,403):break
   except Exception as e:print(str(e)[:100],flush=True)
   time.sleep(2*j+1)
  time.sleep(.45)
 row=dict(event=o['event'],expid=o['expid'],url=link,sha256='missing')
 if p.exists():
  h=fits.getheader(p)
  assert abs(float(h['OBSJD'])-2400000.5-float(r['mjd']))<.00001 and h['FILTER'][-1]==o['band']
  row['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
 print(o['event'],o['expid'],row['sha256'][:9],flush=True)
 return row
if __name__=='__main__':
 Path('frames').mkdir(exist_ok=True)
 with ThreadPoolExecutor(2) as pool:ans=list(pool.map(fetch,picks))
 if ans!=read('sources.csv'):raise ValueError('Missing or changed archive data. Compare to the original manifest.')
 print('All 25 cutouts verified.')
