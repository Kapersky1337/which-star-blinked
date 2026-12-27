"""Compare the frozen inputs to current public releases without overwriting them."""
import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

for key in sorted(Path('archive').glob('*.json')):
    meta=json.loads(key.read_text())
    try:
        with urlopen(meta['url'],timeout=90) as response:
            raw=response.read()
        digest=hashlib.sha256(raw).hexdigest()
        status='same bytes'
        if digest!=meta['sha256']:
            local=list(csv.reader(key.with_suffix('.csv').open()))
            remote=list(csv.reader(raw.decode('utf-8-sig').splitlines()))
            matches=remote and remote[0]==local[0] and sorted(remote[1:])==sorted(local[1:])
            status='same rows, different bytes' if matches else 'changed rows'
        print(key.stem, status, digest)
    except (OSError,UnicodeError,csv.Error) as error:
        print(key.stem, 'unavailable', error)
