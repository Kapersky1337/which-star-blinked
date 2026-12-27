"""Test the parser with standard images and the same four apertures as the Python reduction."""
import csv,subprocess,json,tempfile
from pathlib import Path
import numpy as np
from astropy.io import fits

root=Path(__file__).resolve().parent
def sample(folder):
 cards={'CTYPE1':'RA---TAN','CTYPE2':'DEC--TAN','CRVAL1':92.03,'CRVAL2':.70344,'CRPIX1':129.,'CRPIX2':129.,'CD1_1':-1/3600,'CD1_2':0.,'CD2_1':0.,'CD2_2':1/3600,'EXPTIME':20.,'DATE-OBS':'2027-01-03T15:55:50.000','FILTER':'R','SATURATE':110}
 for dtype in ['uint8','int16','uint16','int32','float32','float64']:
  data=np.full((256,256),12,dtype=dtype);data[128,128]=132
  fits.writeto(folder/(dtype+'.fits'),data,fits.Header(cards))
 for name,override in [('bary',{'TREFPOS':'BARYCENTER'}),('sun',{'TREFPOS':'HELIOCENTER'}),('space',{'TIMEREF':'SOLARSYSTEM'}),('tdb',{'TIMESYS':'TDB'}),('avg',{'DATE-AVG':'2027-01-03T15:55:58.000'}),('wrong',{'CRVAL1':45.}),('scan',{'CTYPE1':'RA---AIT'}),('long',{'FILTER':"v'2/3"}),('badtime',{'DATE-OBS':'2027-01-03'})]:
  fits.writeto(folder/(name+'.fits'),data,fits.Header(cards|override))
 b=(folder/'int16.fits').read_bytes()
 (folder/'partial.fits').write_bytes(b[:-3600])
 (folder/'badcd.fits').write_bytes(b.replace(next(b[i:i+80] for i in range(0,2880,80) if b[i:i+5]==b'CD1_2'),b'CD1_2   =                   ??'.ljust(80)))
 (folder/'nonimage.fits').write_bytes(b'not a fits image')
 data[128,128]=np.nan
 fits.writeto(folder/'nan.fits',data,fits.Header(cards))

code="""
import {readFileSync} from 'node:fs'
import assert from 'node:assert/strict'
import {extract,read} from './fits.mjs'
const {images,truth,dir}=JSON.parse(readFileSync(0,'utf8'))
function frame(file){
 const b=readFileSync(file+'.fits')
 return extract(b.buffer.slice(b.byteOffset,b.byteOffset+b.length))
}
for(const name of ['uint8','int16','uint16','int32','float32','float64']){
 const f=frame(dir+'/'+name)
 assert.equal(f.midpoint,'2027-01-03T15:56:00.000Z')
 const m=read(f.stamps[0],4,f.saturation)
 assert.equal(m.peak,132); assert.equal(m.sky,12); assert.equal(m.flux,120)
 assert.equal(m.saturated,true);assert.equal(read(f.stamps[0],4,null).saturated,null)
}
for(const name of ['wrong','scan','badcd','partial','nonimage'])assert.throws(()=>frame(dir+'/'+name))
for(const mode of ['tdb','bary','sun','space'])assert.equal(frame(dir+'/'+mode).midpoint,'')
assert.equal(frame(dir+'/badtime').midpoint,'')
assert.equal(frame(dir+'/avg').midpoint,'2027-01-03T15:55:58.000Z')
assert.equal(frame(dir+'/long').filter,"v'2/3")
assert.equal(read(frame(dir+'/nan').stamps[0],4,null),null)
let worst=0,n=0
const data=new Map()
for(const row of truth){
 if(!data.has(row.expid))data.set(row.expid,frame(images+'/'+row.expid))
 const f=data.get(row.expid)
 for(let i=0;i<4;i++){
   const value=read(f.stamps[i],Number(row.radius),f.saturation)
   const key='ABCD'[i]
   worst=Math.max(worst,Math.abs(Number(row[key])-value.flux))
   assert.equal(value.saturated,Boolean(Number(row['sat_'+key])))
   n++
 }
}
assert.equal(data.size,25);assert.equal(n,400);assert(worst<.0001)
console.log('Passed 400 flux and saturation checks. Largest rounding difference',worst)
"""
if __name__=='__main__':
 import sys
 frames=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root/'../../research/frames'
 packages=root/'../node_modules'
 if len(sys.argv)>2:packages=Path(sys.argv[2]).resolve()
 with tempfile.TemporaryDirectory() as d:
  folder=Path(d)
  sample(folder)
  truth=list(csv.DictReader(open(frames/'apertures.csv')))
  subprocess.run([packages/'.bin/esbuild',root/'fits.ts','--bundle','--format=esm','--outfile='+str(folder/'fits.mjs')],check=True)
  subprocess.run(['node','--input-type=module','-e',code],input=json.dumps(dict(images=str(frames),truth=truth,dir=d)),text=True,check=True,cwd=folder)
