from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np, csv, subprocess, json
root=Path(__file__).resolve().parent
targets=root/'../../targets.csv'
frames=root/'../../research/frames'
stars=np.array([(float(r['RA_ICRS_deg_epoch_2016']),float(r['Dec_ICRS_deg_epoch_2016'])) for r in csv.DictReader(targets.open())])
test=[]
def add(label,name,h,sky):
 h=dict((k,v) for k,v in h.items() if k and k not in ['COMMENT','HISTORY'] and type(v) in {int,float,str,bool})
 w=WCS(fits.Header(h))
 predicted=w.all_world2pix(sky,0,tolerance=1e-10,maxiter=80,adaptive=True)
 assert np.isfinite(predicted).all()
 test.append(dict(label=label,name=name,h=h,sky=sky.tolist(),xy=predicted.tolist()))
for p in sorted(frames.glob('*.fits')):
 add('ZTF TPV',p.name,fits.getheader(p),stars)
assert len(test)==25 and len(stars)==4
ref=dict(CTYPE1='RA---TAN',CTYPE2='DEC--TAN',CRPIX1=1024.65,CRPIX2=1082.25,CRVAL1=359.988,CRVAL2=68.2,CUNIT1='deg',CUNIT2='deg',RADESYS='ICRS')
cd=dict(CD1_1=-.000312,CD1_2=.00006,CD2_1=.000072,CD2_2=.000308)
base=ref|cd
pc=ref|dict(CDELT1=-.00026,CDELT2=.00035,PC1_1=.8,PC1_2=-.6,PC2_1=.6,PC2_2=.8)
sip=dict(CTYPE1='RA---TAN-SIP',CTYPE2='DEC--TAN-SIP',A_ORDER=4,B_ORDER=3,A_2_0=3e-6,A_2_1=2e-9,A_1_1=-3e-6,A_0_4=1e-12,B_1_1=1e-6,B_0_2=2e-6,B_1_2=-5e-9)
tpv=dict(CTYPE1='RA---TPV',CTYPE2='DEC--TPV',PV1_1=1.,PV2_1=1.,PV1_0=-1e-4,PV2_3=2e-4,PV1_11=-1e-2,PV2_23=.02,PV1_19=-.02,PV2_28=-.04,PV1_39=.04,PV2_38=-.1)
rng=np.random.default_rng(7263)
sky=np.array([[359.988,68.2]]+[[ra%360,d] for ra,d in rng.uniform([359.58,68.05],[360.36,68.33],(39,2))])
for name,h in [('CD TAN',base),('PC TAN',pc),('CDELT TAN',ref|dict(CDELT1=-.0003,CDELT2=.0003)), ('CD SIP',base|sip),('PC SIP',pc|sip),('TPV radial',base|tpv)]:
 add(name,name,h,sky)
node="""
import {project} from './wcs.ts'
import {readFileSync} from 'node:fs'
const test=JSON.parse(readFileSync(0,'utf8'))
const by={}
for(const {name,h,sky,xy,label} of test){
  for(let i=0;i<sky.length;i++){
    const {x,y}=project(h,...sky[i])
    const d=Math.hypot(x-xy[i][0],y-xy[i][1])
    if(!Number.isFinite(d)||d>1e-5)throw new Error(name+' '+i+' residual '+d)
    ;(by[label]??=[]).push(d)
  }
}
for (const [key,errors] of Object.entries(by)) console.log(key,errors.length,'max',Math.max(...errors),'RMS', Math.sqrt(errors.reduce((s,d)=>s+d*d,0)/errors.length))
const tan=test[25].h,sip=test[28].h,tpv=test[30].h
const bad=[
 {}, {...tan,CTYPE1:'RA---SIN'}, {...tan,CTYPE2:'DEC--TNX'}, {...tan,CRPIX1:undefined}, {...tan,CRVAL2:100},
 {...tan,CD1_1:0,CD1_2:0}, {...tan,CD2_2:NaN}, {...tan,PC1_1:1}, {...tan,CDELT2:0.01}, {...tan,CROTA2:52},
 {...tan,A_ORDER:3}, {...tan,PV1_1:1}, {...tan,LONPOLE:20}, {...tan,CUNIT2:'rad'}, {...tan,WCSAXES:3},
 {...tan,RADESYS:'FK4'}, {...tan,EQUINOX:1950}, {...tan,CPDIS1:'LOOKUP'}, {...tan,CRPIX1:false},
 {...sip,B_ORDER:undefined}, {...sip,A_ORDER:10}, {...sip,A_4_2:1}, {...sip,A_0_1:.2},
 {...tpv,PV1_40:1}, {...tpv,PV2_7:'oops'}, {...tpv,PV1_1:0,PV1_11:0,PV1_19:0,PV1_39:0},
]
const invalid=bad.map(h=>[h,359.99,68.2]).concat([[tan,180,-68.2],[tan,NaN,0],[tan,0,-91]])
for (let i=0;i<invalid.length;i++){let ok=false;try{project(...invalid[i])}catch{ok=true};if(!ok)throw new Error('Failed to reject '+i)}
console.log('Unsupported and malformed cases rejected',invalid.length)
"""
subprocess.run(['node','--input-type=module','-e',node],input=json.dumps(test),text=True,check=True,cwd=root)
