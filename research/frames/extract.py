from flux import *
from datetime import datetime
import struct,base64,json
apertures=[r for r in read('apertures.csv') if int(r['radius'])==4]
groups={}
for a,row in zip(apertures,read('sources.csv'),strict=True):
 img,h,pos=image(row)
 assert a['expid']==row['expid']
 table={}
 for s in 'ACD':
  x,y=pos[s]; ix,iy=round(x),round(y)
  patch=img[iy-13:iy+14,ix-13:ix+14].astype('<f4')
  assert np.isfinite(patch).all()
  table[s]=dict(dx=x-ix,dy=y-iy,pixels=base64.b64encode(patch.tobytes()).decode())
 date=datetime.strptime(raw[a['expid']]['filefracday'][:8],'%Y%m%d')
 groups.setdefault(a['event'],[]).append(dict(id=a['expid'],url=row['url'],date=date.strftime('%d %b %Y').lstrip('0'),day=date.strftime('%d %b').lstrip('0'),band=a['filter'],zp=h['MAGZP'],psf=h['SEEING'],stars=table))
for k,v in groups.items():
 v.sort(key=lambda r:float(raw[r['id']]['mjd']))
 assert v[2]['id']==k
Path('visits.json').write_text(json.dumps(list(groups.values()),separators=(',',':')))
