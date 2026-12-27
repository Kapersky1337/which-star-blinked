"""Download the public IRSA science cutouts and verify the main comparisons."""
from pathlib import Path
from hashlib import sha256
import csv,subprocess,sys,time
from urllib.request import urlopen
root=Path(__file__).resolve().parent
def digest(path):return sha256(path.read_bytes()).hexdigest()
def call(folder,script):
 subprocess.run([sys.executable,script+'.py'],cwd=root/folder,check=True)
for row in csv.DictReader((root/'frames/sources.csv').open()):
 p=root/'frames'/(row['expid']+'.fits')
 if not p.exists():
  url=row['url']
  if not url.startswith('https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/'):raise ValueError('Invalid archive address')
  for attempt in range(4):
   try:
    with urlopen(url,timeout=45) as req:data=req.read()
    if sha256(data).hexdigest()!=row['sha256']:raise ValueError('Archive content changed for '+row['expid'])
    p.write_bytes(data)
    break
   except OSError:
    if attempt==3:raise
    time.sleep(2**(1+attempt))
 if digest(p)!=row['sha256']:raise ValueError('Check '+str(p))
print('Verified 25 cutouts')
for folder,script in [('frames','flux'),('frames','extract'),('centroid','localize'),('centroid','perturb'),('orbit','geometry'),('orbit','compare'),('orbit','transfer_check'),('orbit','bound'),('orbit','checks')]:
 call(folder,script)
rows=[r for r in csv.DictReader((root/'frames/loss.csv').open()) if r['radius']=='4']
assert [float(r['loss_pct']) for r in rows]==[32.27,34.92,22.86,8.7,15.88]
fits=list(csv.DictReader((root/'orbit/transfer.csv').open()))
assert len(fits)==24 and sum(float(r['lower_flux'])>1 for r in fits)==9
print('5 fixed-aperture measurements and 24 orbit shape trials verified')
