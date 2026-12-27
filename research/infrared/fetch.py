"""Download only the specified W1 cutouts in the frozen frame list."""
import csv
import gzip
import io
from pathlib import Path
import sys
from time import sleep

from astropy.io import fits
import requests

SOURCE = 'https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm'
FRAMES = Path(__file__).with_name('frames.csv')

def url(frame, kind):
    scan, n = frame.split('_')
    seq = n.zfill(3)
    suffix = '.gz' if kind == 'msk' else ''
    path = f'{scan[-2:]}/{scan}/{seq}/{scan}{seq}-w1-{kind}-1b.fits{suffix}'
    return f'{SOURCE}/{path}?center=92.0368,0.6995&size=112pix'

def download(folder, frame, kind):
    path = folder / f'{frame}_{kind}.fits'
    if path.exists():
        return
    with requests.get(url(frame, kind), stream=True, timeout=35) as response:
        response.raise_for_status()
        payload = bytearray()
        for chunk in response.iter_content(8192):
            payload.extend(chunk)
            if len(payload) > 240000:
                raise ValueError('Cutout exceeds size limit')
    if payload.startswith(b'\x1f\x8b'):
        payload = gzip.decompress(payload)
    with fits.open(io.BytesIO(payload)) as hdus:
        shape = hdus[0].shape
        if len(shape)!=2 or min(shape) < 1 or max(shape)>115:
            raise ValueError(f'Unexpected cutout dimensions {shape}')
        print(frame, kind, shape, len(payload),flush=True)
    path.write_bytes(payload)
    sleep(.35)

if __name__=='__main__':
    folder = Path(sys.argv[1])
    folder.mkdir(parents=True, exist_ok=True)
    with FRAMES.open() as source:
        for row in csv.DictReader(source):
            for kind in ('int','msk'):
                download(folder,row['frame'],kind)
