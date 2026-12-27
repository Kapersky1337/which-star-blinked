"""Compare downloaded data digests and numerical outputs with this release."""
from pathlib import Path
import csv
import hashlib
import json
import math
import sys

ROOT=Path(__file__).resolve().parent
out=Path(sys.argv[1])


def check(a,b,name):
    if a==b:
        return
    if isinstance(a,dict) and isinstance(b,dict) and a.keys()==b.keys():
        for k,v in a.items():
            check(v,b[k],name+' '+str(k))
        return
    if isinstance(a,list) and isinstance(b,list) and len(a)==len(b):
        for k,(i,j) in enumerate(zip(a,b)):
            check(i,j,name+' '+str(k))
        return
    try:
        if math.isclose(float(a),float(b),rel_tol=0,abs_tol=1.01e-5):
            return
    except (ValueError,TypeError):
        pass
    raise ValueError(f'{name} mismatch, expected {a}, found {b}')


for line in (ROOT/'freeze.sha256').read_text().splitlines():
    expected,name=line.split()
    if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=expected:
        raise ValueError(f'Changed plan or frame list in {name}')
for name in ['pixels.csv','photometry.csv','differences.csv','registered.csv','ring.csv','grids.json']:
    with (ROOT/name).open() as left, (out/name).open() as right:
        if name.endswith('.csv'):
            check(list(csv.reader(left)),list(csv.reader(right)),name)
        else:
            check(json.load(left),json.load(right),name)
    print('Verified',name)
