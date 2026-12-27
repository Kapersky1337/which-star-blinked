from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import numpy as np
from pathlib import Path
import csv,hashlib,json,sys
root=Path(sys.argv[1]).resolve()
cat=list(csv.DictReader(open(root/'targets.csv')))
frames=root/'research/frames'
source=Path(sys.argv[2]) if len(sys.argv)>2 else frames
files=list(csv.DictReader(open(frames/'sources.csv')))[:5]
data=[]
for f in files:
 path=source/(f['expid']+'.fits')
 assert hashlib.sha256(path.read_bytes()).hexdigest()==f['sha256']
 img,h=fits.getdata(path,header=True)
 w=WCS(h)
 stamps=[]
 for row in cat:
  ra,dec=float(row['RA_ICRS_deg_epoch_2016']),float(row['Dec_ICRS_deg_epoch_2016'])
  (x,y),(nx,ny)=w.all_world2pix([[ra,dec],[ra,dec+1/3600]],0)
  ix,iy=round(x),round(y)
  scale=1/np.hypot(nx-x,ny-y)
  cut=img[iy-14:iy+15,ix-14:ix+15]
  assert cut.shape==(29,29) and np.isfinite(cut).all()
  stamps.append(dict(x=x-ix,y=y-iy,scale=scale,pixels=np.round(cut.astype(float),5).ravel().tolist()))
 utc=Time(h['OBSJD']+0.5*h['EXPTIME']/86400,format='jd',scale='utc').isot+'Z'
 data.append(dict(midpoint=utc,seconds=h['EXPTIME'],saturation=h['SATURATE'],filter=h['FILTER'],timeKey='OBSJD',stamps=stamps))
data.sort(key=lambda x:x['midpoint'])
Path('sample.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False))
print([x['midpoint'] for x in data])
