"""Run in this directory. Downloads only from the source URLs documented below."""
from pathlib import Path
import argparse, csv, hashlib, io, json, os, subprocess, sys, zipfile
import requests

URL='https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=92.0301168&dec=0.703441&y=13&x=13&units=px&sector=111'
parser=argparse.ArgumentParser()
parser.add_argument('--cutout',type=Path,help='Already extracted local FITS from the identical cutout request')
parser.add_argument('--offline',action='store_true',help='Do not download missing inputs')
args=parser.parse_args()
os.chdir(Path(__file__).resolve().parent)
def fetch(url):
 if args.offline:raise FileNotFoundError('Required input missing for offline replay')
 r=requests.get(url,timeout=120)
 r.raise_for_status()
 return r.content
inputs=Path('inputs')
inputs.mkdir(exist_ok=True)
cutout=args.cutout or inputs/'astrocut.fits'
if not cutout.exists():
 if args.cutout:raise FileNotFoundError(str(cutout))
 with zipfile.ZipFile(io.BytesIO(fetch(URL))) as z:
  files=[s for s in z.namelist() if s.endswith('.fits')]
  if len(files)!=1:raise ValueError('Unexpected TESSCut result')
  cutout.write_bytes(z.read(files[0]))
os.environ['TESS111']=str(cutout.resolve())
import evidence
if evidence.hashes()!=json.loads(Path('fingerprint.json').read_text()):
 raise ValueError('Archive arrays or astrometry changed. Inspect revision before replay.')
for row in csv.DictReader(open('source.csv')):
 f=inputs/row['path']
 if not f.exists():
  content=fetch(row['url'])
  if hashlib.sha256(content).hexdigest()!=row['sha256']:raise ValueError('Response file differs from the measured version')
  f.write_bytes(content)
for script in ['baseline','model','controls','sensitivity','chart']:
 subprocess.run([sys.executable,script+'.py'],check=True)
def table(name):return list(csv.DictReader(open(name+'.csv')))
fits=table('prffits')
assert len(fits)==72 and all(float(r['offset_A'])<float(r['offset_B']) for r in fits)
for r,expect in zip([z for z in fits if z['hw']=='0.0847' and z['r']=='3.0' and z['reg']=='True' and z['model']=='standard'],[22.043,45.7493],strict=True):
 assert abs(float(r['lossA'])-expect)<.01
inj=table('injections')
assert len(inj)==552 and len(table('nulls'))==69
print('Free fit errors in 552 injections',sum(int(z['wrong_free']) for z in inj))
print('Replay checks passed.')
