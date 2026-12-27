"""Fetch two public ESA Gaia DR4 spectral tables and check the archived responses."""
import requests,csv,hashlib
from pathlib import Path
out=Path('inputs')
out.mkdir(exist_ok=True)
for item in csv.DictReader(open('input.csv')):
 dest=out/(item['star']+'-EPOCH_SPECTRUM_RVS.csv')
 if dest.exists(): body=dest.read_bytes()
 else:
  response=requests.get(item['url'],timeout=120)
  response.raise_for_status()
  body=response.content
 if hashlib.sha256(body).hexdigest()!=item['sha256']:
  raise ValueError('Archive response changed. Inspect ordering, format or data revision before replay.')
 if not dest.exists(): dest.write_bytes(body)
 print(item['star'],len(body),'bytes matched')
