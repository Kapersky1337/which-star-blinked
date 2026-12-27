import {project} from './wcs'

type Value = string | number | boolean
type Header = Record<string, Value>
export type Stamp = { x: number, y: number, pixels: number[], scale: number }
export const sources = [
  ['A', 92.03011652485442, 0.703440109781399, 'Faint target'],
  ['B', 92.03571669071134, 0.7104271061354727, 'Bright neighbor'],
  ['C', 92.01692360149984, 0.693595088565117, 'Comparison 1'],
  ['D', 92.0568070749922, 0.6956591794351316, 'Comparison 2'],
] as const
export const edge = 14
export const side = edge * 2 + 1
export type Frame = {
  midpoint: string
  timeKey: string
  filter: string
  seconds: number | null
  saturation: number | null
  stamps: (Stamp | null)[]
}
export type Reading = {flux:number, peak:number, sky:number, saturated:boolean | null}
export const median = (a:number[]) => {
  const s = [...a].sort((x,y)=>x-y)
  return (s[Math.floor((s.length-1)/2)]+s[Math.floor(s.length/2)]) / 2
}
function parseCard(text:string):Value | undefined {
  const s=text.trim()
  if (s.startsWith("'")) {
    let out=''
    for (let j=1;j<s.length;j++) {
      if (s[j]!=="'") out+=s[j]
      else if (s[j+1]==="'") { out+="'"; j++ }
      else return out.trim()
    }
    throw new Error('Unterminated FITS text value.')
  }
  const value=s.split('/')[0].trim()
  if (value==='T'||value==='F') return value==='T'
  if (/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[DdEe][+-]?\d+)?$/.test(value)) {
    const result=Number(value.replace(/[Dd]/,'e'))
    if (Number.isFinite(result)) return result
  }
}
function headerOf(buf:ArrayBuffer){
  const dec=new TextDecoder('ascii')
  const h:Header=Object.create(null)
  for (let offset=0;offset+80<=Math.min(buf.byteLength,2880*256);offset+=80){
    const card=dec.decode(new Uint8Array(buf,offset,80))
    const key=card.slice(0,8).trim()
    if (!offset && key!=='SIMPLE') throw new Error('Choose an uncompressed primary FITS image.')
    if (key==='END') return {h,offset:2880*Math.ceil((offset+80)/2880)}
    if (card.slice(8,10)!=='= '||!key||key==='HIERARCH')continue
    const value=parseCard(card.slice(10))
    if (value===undefined && /^(?:CD[12]_[12]|PC[12]_[12]|PV[12]_\d+|[AB]P?_(?:ORDER|\d+_\d+)|CDELT[12]|CRPIX[12]|CRVAL[12]|CROTA[12]|BSCALE|BZERO)$/.test(key))
      throw new Error('Unreadable scaling or plate solution.')
    if (value!==undefined) {
      if (key in h && h[key]!==value) throw new Error('Conflicting FITS header values.')
      h[key]=value
    }
  }
  throw new Error('Missing or oversized FITS header.')
}
function num(x:Value){return typeof x==='number' ? x : null}
function time(h:Header,seconds:number|null){
  const unknown={midpoint:'',timeKey:''}
  if(String(h.TIMESYS??'UTC').trim().toUpperCase()!=='UTC')return unknown
  if(!['TOPOCENTER','GEOCENTER'].includes(String(h.TREFPOS??'TOPOCENTER').trim().toUpperCase()))return unknown
  if(!['LOCAL','GEOCENTRIC','GEOCENTER','TOPOCENTER'].includes(String(h.TIMEREF??'LOCAL').trim().toUpperCase()))return unknown
  for (const key of ['DATE-AVG','MJD-AVG','DATE-OBS','MJD-OBS','OBSMJD','OBSJD']) {
    const val=h[key]
    if(val===undefined)continue
    let ms=NaN
    if (typeof val==='number'&&!key.startsWith('DATE')) ms=(val-(key==='OBSJD'?2440587.5:40587))*86400000
    if (typeof val==='string'&&key.startsWith('DATE')&&/^\d{4}-\d\d-\d\d[T ]\d\d:\d\d:\d\d(\.\d+)?Z?$/.test(val)){
      const stamp=val.replace(' ','T').replace(/Z$/,'')
      const date=new Date(stamp+'Z')
      if(Number.isFinite(+date)&&date.toISOString().slice(0,19)===stamp.slice(0,19))ms=+date
    }
    if (!Number.isFinite(ms)||Math.abs(ms)>8e12) continue
    if (!key.endsWith('AVG')) {
      if (!seconds)return unknown
      ms+=seconds*500
    }
    return {midpoint:new Date(Math.round(ms)).toISOString(),timeKey:key}
  }
  return unknown
}
export function extract(buf:ArrayBuffer):Frame {
  const {h,offset}=headerOf(buf)
  const width=Number(h.NAXIS1),height=Number(h.NAXIS2),bits=Number(h.BITPIX)
  if (h.SIMPLE!==true || h.NAXIS!==2 || !Number.isSafeInteger(width)|| !Number.isSafeInteger(height)||width<side||height<side||h.GROUPS===true)
    throw new Error('Need a single 2D primary image of at least 29 × 29 pixels.')
  if (![8,16,32,-32,-64].includes(bits))throw new Error('Unsupported FITS pixel type.')
  const bytes=Math.abs(bits)/8
  if(offset+width*height*bytes>buf.byteLength)throw new Error('Truncated image.')
  const pixels=new DataView(buf,offset)
  if ((h.BSCALE!==undefined && (!num(h.BSCALE))) || (h.BZERO!==undefined&&num(h.BZERO)===null)) {
    throw new Error('Invalid FITS data scaling.')
  }
  const factor=num(h.BSCALE)??1
  const base=num(h.BZERO)??0
  function pixel(x:number,y:number){
    const k=bytes*(y*width+x)
    const v=bits===8?pixels.getUint8(k):bits===16?pixels.getInt16(k):bits===32?pixels.getInt32(k):bits===-32?pixels.getFloat32(k):pixels.getFloat64(k)
    return bits>0 && h.BLANK===v ? NaN : v*factor+base
  }
  const stamps=sources.map(([,ra,dec]):Stamp|null=>{
    const p=project(h,ra,dec)
    const north=project(h,ra,dec+1/3600)
    const scale=1/Math.hypot(north.x-p.x,north.y-p.y)
    if (!Number.isFinite(p.x+p.y+scale)||scale<=0)throw new Error('Invalid plate solution.')
    const ix=Math.round(p.x),iy=Math.round(p.y)
    if(ix-edge<0||ix+edge>=width||iy-edge<0||iy+edge>=height)return null
    const patch:number[]=[]
    for(let y=iy-edge;y<=iy+edge;y++)for(let x=ix-edge;x<=ix+edge;x++)patch.push(pixel(x,y))
    return {x:p.x-ix,y:p.y-iy,pixels:patch,scale}
  })
  if(!stamps[0])throw new Error('The target or its background annulus falls outside this image.')
  const dur=num(h.EXPTIME)??num(h.EXPOSURE)
  const seconds=dur!==null&&dur>0&&dur<=86400?dur:null
  const sat=num(h.SATURATE)
  return {...time(h,seconds),seconds,saturation:sat!==null&&sat>0?sat:null,filter:String(h.FILTER??'').slice(0,32),stamps}
}
export function read(s:Stamp|null,radius:number,saturation:number|null):Reading|null {
  if (!s||![3,4,5,6].includes(radius)) return null
  let raw=0,area=0,peak=-Infinity,invalid=false,skyCount=0
  const sky:number[]=[]
  s.pixels.forEach((value,k)=>{
    const dx=k%side-edge-s.x,dy=Math.floor(k/side)-edge-s.y
    const d2=dx*dx+dy*dy
    if (d2>=64&&d2<144) {
      skyCount++
      if (Number.isFinite(value))sky.push(value)
    }
    if (d2>(radius+.71)**2)return
    let weight=1
    if(d2>=(radius-.71)**2){
      weight=0
      for(let j=0;j<16;j++)for(let i=0;i<16;i++){
        if((dx+(i-7.5)/16)**2+(dy+(j-7.5)/16)**2<radius**2)weight+=1/256
      }
    }
    if(!weight)return
    if(!Number.isFinite(value)){invalid=true;return}
    peak=Math.max(peak,value)
    raw+=value*weight
    area+=weight
  })
  if(invalid||sky.length<skyCount*.95||area===0)return null
  const bg=median(sky)
  const flux=raw-bg*area
  if(!Number.isFinite(flux))return null
  return {flux,peak,sky:bg,saturated:saturation===null?null:peak>=saturation}
}
