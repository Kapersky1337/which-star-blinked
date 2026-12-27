"""Retrieve the frozen IRSA request set or use an existing local cache."""
import csv
import hashlib
import json
from pathlib import Path
import os
import time
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen

def entries(text):
    # Preserve leading zeroes in artifact and moon flags.
    lines=text.splitlines()
    header=next(line for line in lines if line.startswith('|'))
    marks=[j for j,c in enumerate(header) if c=='|']
    keys=[k.strip() for k in header.strip('|').split('|')]
    def parse(line):
        return {k:line[a+1:b].strip() for a,b,k in zip(marks,marks[1:],keys)}
    result=[parse(line) for line in lines if line.strip() and line[0] not in ('|',chr(92))]
    count=next(line for line in lines if line.startswith(chr(92)+'RowsRetrieved'))
    if len(result)!=int(count.split('=')[1]):
        raise ValueError('Incomplete IPAC table')
    return result

def digest(rows):
    # Ignore IRSA timestamps and order, only accept the same named columns and cell contents.
    lines=sorted(json.dumps(row,sort_keys=True,separators=(',',':')) for row in rows)
    return hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()

def jobs():
    return {r['name']:r for r in csv.DictReader(open('sources.csv'))}

cache=Path(os.environ.get('WISE_LOCAL','cache'))
def load(name,metadata,download=False):
    path=cache/(name+'.tbl')
    if not path.exists() and download:
        if not metadata['url'].startswith('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?'):
            raise ValueError('Expected an IRSA archive URL')
        for attempt in range(3):
            try:
                with urlopen(metadata['url'],timeout=180) as response:
                    result=response.read(1_000_000).decode()
                parsed=entries(result)
                if digest(parsed)!=metadata['cells_sha256']:
                    raise ValueError('IRSA contents changed: '+name)
                path.write_text(result)
                break
            except (OSError,StopIteration):
                if attempt==2:raise
                time.sleep(2**attempt)
    rows=entries(path.read_text())
    if len(rows)!=int(metadata['n']) or digest(rows)!=metadata['cells_sha256']:
        raise ValueError('Different source data: '+name)
    return rows

def retrieve(job):
    key,meta=job
    n=len(load(key,meta,download=True))
    print(key,n,flush=True)

if __name__=='__main__':
    cache.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(retrieve,jobs().items()))
